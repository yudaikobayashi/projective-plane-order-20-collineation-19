/* vsearch3.c - independent recomputation of the Cayley-net search (f additive). Written from the specification in the notes, without reading ksearch*.c.
   View: line side. The interior points of the base line l_j (pole (0, j), c_0 = 0, c_1 = j, c_2 = kj) are written (x, psi_j(x)) (x != 0);
   the value of cell (j, x) is t = psi_j(x) - x (the index of the point orbit; P_t = (0, t)). The pencils are x = c, y = c, (1-k)x + ky = c.
   Conditions (all necessary for a plane):
     C1 for each x, j -> t is injective (each interior point orbit meets each line through s_0 once)
     C2 for each j, y = t + x distinct and != j;  C3 for each j, h = x + k t distinct and != k j
     C4 for each t, a = j - x distinct and != t;  C5 for each t, b = k j - x distinct and != k t
     C6 two cells (j,x),(j',x') with the same t give the key (j, j', x - x'); each key occurs at most once (by counting, exactly once when complete)
   Search: with forward checking. Branch on a cell value or on a "permutation slot" (a value of C1-C5), whichever has fewest candidates.
   Symmetry: multipliers only (sym=1): the minimum of r(u) = psi_0(u)/u (u a unit) is at u = 1. The first branch is on cell (0,1).
   usage: vsearch3 N k sym D P p donefile   (tasks = nodes at depth D; process those with number mod P == p; env TASKS=file limits to the listed numbers)
          vsearch3 N k sym est R seed       (Knuth estimate) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#ifdef _WIN32
#include <windows.h>
#endif

#define MAXN 20
static int N, K, KINV, SYM;
static int md(int a) { a %= N; return a < 0 ? a + N : a; }
static int inv(int a) { for (int b = 1; b < N; b++) if (md(a * b) == 1) return b; return -1; }

typedef struct {
    uint32_t dom[MAXN][MAXN];
    int8_t asg[MAXN][MAXN];   /* asg[j][x] = t or -1 */
    int8_t rowJ[MAXN][MAXN];  /* rowJ[t][x] = j or -1 */
    uint32_t used[MAXN][MAXN];
    uint32_t colT[MAXN], lineY[MAXN], lineH[MAXN], ptA[MAXN], ptB[MAXN];
    int nasg;
} State;

static State *st;
static unsigned long long nodes, sols;
static int total_cells;

static void init(State *s) {
    memset(s, 0, sizeof *s);
    memset(s->asg, -1, sizeof s->asg);
    memset(s->rowJ, -1, sizeof s->rowJ);
    for (int j = 0; j < N; j++) for (int x = 1; x < N; x++) {
        uint32_t m = 0;
        for (int t = 0; t < N; t++)
            if (t != md(j - x) && md(K * t) != md(K * j - x)) m |= 1u << t;
        s->dom[j][x] = m;
    }
}

#define BIT(v) (1u << (v))
static int assign(State *s, int j, int x, int t) {
    if (s->asg[j][x] >= 0) return 0;
    if (!(s->dom[j][x] & BIT(t))) return 0;
    int y = md(t + x), h = md(x + K * t), a = md(j - x), b = md(K * j - x);
    if (y == j || h == md(K * j) || a == t || b == md(K * t)) return 0;
    if ((s->colT[x] & BIT(t)) || (s->lineY[j] & BIT(y)) || (s->lineH[j] & BIT(h)) || (s->ptA[t] & BIT(a)) || (s->ptB[t] & BIT(b))) return 0;
    /* C6: new keys */
    int nk = 0, kj2[MAXN], ke[MAXN];
    for (int x2 = 1; x2 < N; x2++) {
        int j2 = s->rowJ[t][x2];
        if (j2 < 0) continue;
        int e = md(x - x2), me = md(x2 - x);
        if ((s->used[j][j2] & BIT(e)) || (s->used[j2][j] & BIT(me))) return 0;
        s->used[j][j2] |= BIT(e);
        s->used[j2][j] |= BIT(me);
        kj2[nk] = j2; ke[nk] = e; nk++;
    }
    s->asg[j][x] = t; s->rowJ[t][x] = j; s->nasg++;
    s->colT[x] |= BIT(t); s->lineY[j] |= BIT(y); s->lineH[j] |= BIT(h); s->ptA[t] |= BIT(a); s->ptB[t] |= BIT(b);
    /* eliminations */
    for (int j2 = 0; j2 < N; j2++) s->dom[j2][x] &= ~BIT(t);                         /* C1 */
    for (int x2 = 1; x2 < N; x2++) if (x2 != x) {
        s->dom[j][x2] &= ~BIT(md(t + x - x2));                                         /* C2 */
        s->dom[j][x2] &= ~BIT(md(KINV * (x - x2) + t));                                /* C3 */
    }
    for (int x2 = 1; x2 < N; x2++) {
        s->dom[md(j - x + x2)][x2] &= ~BIT(t);                                         /* C4 */
        s->dom[md(j + KINV * (x2 - x))][x2] &= ~BIT(t);                                /* C5 */
    }
    for (int a2 = 0; a2 < N; a2++) {                                                   /* C6a */
        uint32_t u = s->used[a2][j];
        while (u) { int e = __builtin_ctz(u); u &= u - 1;
            int z = md(x + e); if (z && s->asg[a2][z] < 0) s->dom[a2][z] &= ~BIT(t); }
    }
    for (int i = 0; i < nk; i++) {                                                      /* C6b */
        int j2 = kj2[i], e = ke[i];
        for (int w = 1; w < N; w++) {
            if (s->asg[j2][w] >= 0) { int z = md(w + e); if (z && s->asg[j][z] < 0) s->dom[j][z] &= ~BIT(s->asg[j2][w]); }
            if (s->asg[j][w] >= 0) { int z = md(w - e); if (z && s->asg[j2][z] < 0) s->dom[j2][z] &= ~BIT(s->asg[j][w]); }
        }
    }
    return 1;
}

/* independent check of a complete assignment: every key exactly once, excluded keys zero times */
static int fullcheck(const State *s) {
    static int cnt[MAXN][MAXN][MAXN];
    memset(cnt, 0, sizeof cnt);
    for (int j = 0; j < N; j++) for (int x = 1; x < N; x++)
        for (int j2 = 0; j2 < N; j2++) for (int x2 = 1; x2 < N; x2++) {
            if (j == j2 && x == x2) continue;
            if (s->asg[j][x] == s->asg[j2][x2]) cnt[j][j2][md(x - x2)]++;
        }
    for (int j = 0; j < N; j++) for (int j2 = 0; j2 < N; j2++) for (int e = 0; e < N; e++) {
        int want = 1;
        if (e == 0 || (j != j2 && (e == md(j - j2) || e == md(K * (j - j2))))) want = 0;
        if (cnt[j][j2][e] != want) return 0;
    }
    return 1;
}

/* choice of the branch. Returns the number of candidates (0 = dead end). kind 0: cell (A,B), cand = bits of t.
   kind 1..5: slot; for each bit i of cand, (j, x, t) is returned in out. */
#define MAXC (MAXN * MAXN * 2)
typedef struct { int n; int j[MAXC], x[MAXC], t[MAXC], j2[MAXC], x2[MAXC]; } Choice;
static int USEKEY = 1;
static int LINEORD = 0;
static int choose(const State *s, Choice *c) {
    int best = 1 << 30;
    c->n = 0;
    /* cells */
    int bj = -1, bx = -1;
    for (int j = 0; j < N; j++) for (int x = 1; x < N; x++) if (s->asg[j][x] < 0) {
        int p = __builtin_popcount(s->dom[j][x]);
        if (p < best) { best = p; bj = j; bx = x; if (p == 0) return 0; }
    }
    int kind = 0, k1 = -1, k2 = -1, k3 = -1;
    if (best > 1) {
        /* S1 (x,t) */
        for (int x = 1; x < N && best > 1; x++) for (int t = 0; t < N; t++) if (!(s->colT[x] & BIT(t))) {
            int p = 0; for (int j = 0; j < N; j++) if (s->asg[j][x] < 0 && (s->dom[j][x] & BIT(t))) p++;
            if (p < best) { best = p; kind = 1; k1 = x; k2 = t; if (p == 0) return 0; if (p == 1) break; }
        }
        /* S2 (j,y), S3 (j,h) */
        for (int j = 0; j < N && best > 1; j++) for (int v = 0; v < N; v++) {
            if (v != j && !(s->lineY[j] & BIT(v))) {
                int p = 0; for (int x = 1; x < N; x++) if (s->asg[j][x] < 0 && (s->dom[j][x] & BIT(md(v - x)))) p++;
                if (p < best) { best = p; kind = 2; k1 = j; k2 = v; if (p == 0) return 0; if (p == 1) break; }
            }
            if (v != md(K * j) && !(s->lineH[j] & BIT(v))) {
                int p = 0; for (int x = 1; x < N; x++) if (s->asg[j][x] < 0 && (s->dom[j][x] & BIT(md(KINV * (v - x))))) p++;
                if (p < best) { best = p; kind = 3; k1 = j; k2 = v; if (p == 0) return 0; if (p == 1) break; }
            }
        }
        /* S4 (t,a), S5 (t,b) */
        for (int t = 0; t < N && best > 1; t++) for (int v = 0; v < N; v++) {
            if (v != t && !(s->ptA[t] & BIT(v))) {
                int p = 0; for (int x = 1; x < N; x++) { int j = md(v + x); if (s->asg[j][x] < 0 && (s->dom[j][x] & BIT(t))) p++; }
                if (p < best) { best = p; kind = 4; k1 = t; k2 = v; if (p == 0) return 0; if (p == 1) break; }
            }
            if (v != md(K * t) && !(s->ptB[t] & BIT(v))) {
                int p = 0; for (int x = 1; x < N; x++) { int j = md(KINV * (v + x)); if (s->asg[j][x] < 0 && (s->dom[j][x] & BIT(t))) p++; }
                if (p < best) { best = p; kind = 5; k1 = t; k2 = v; if (p == 0) return 0; if (p == 1) break; }
            }
        }
    }

    /* S6: key (j, j', e) (if not excluded) is matched exactly once */
    if (best > 1 && USEKEY) {
        for (int j = 0; j < N && best > 1; j++) for (int jj = j; jj < N && best > 1; jj++) {
            int ex1 = md(j - jj), ex2 = md(K * (j - jj));
            for (int e = 1; e < N; e++) {
                if (j == jj && e > N - e) continue;
                if (j != jj && (e == ex1 || e == ex2)) continue;
                if (s->used[j][jj] & BIT(e)) continue;
                int p = 0;
                for (int x = 1; x < N; x++) { int x2 = md(x - e); if (!x2) continue;
                    int a = s->asg[j][x], b = s->asg[jj][x2];
                    if (a >= 0 && b >= 0) continue;
                    if (a >= 0) p += (s->dom[jj][x2] >> a) & 1;
                    else if (b >= 0) p += (s->dom[j][x] >> b) & 1;
                    else p += __builtin_popcount(s->dom[j][x] & s->dom[jj][x2]);
                    if (p >= best) break; }
                if (p < best) { best = p; kind = 6; k1 = j; k2 = jj; k3 = e; if (p == 0) return 0; if (p == 1) break; }
            }
        }
    }
    for (int i = 0; i < MAXC; i++) { c->j2[i] = -1; }
    if (kind == 0) {
        uint32_t m = s->dom[bj][bx];
        while (m) { int t = __builtin_ctz(m); m &= m - 1; c->j[c->n] = bj; c->x[c->n] = bx; c->t[c->n] = t; c->n++; }
    } else if (kind == 1) {
        for (int j = 0; j < N; j++) if (s->asg[j][k1] < 0 && (s->dom[j][k1] & BIT(k2))) { c->j[c->n] = j; c->x[c->n] = k1; c->t[c->n] = k2; c->n++; }
    } else if (kind == 2 || kind == 3) {
        for (int x = 1; x < N; x++) { int t = kind == 2 ? md(k2 - x) : md(KINV * (k2 - x));
            if (s->asg[k1][x] < 0 && (s->dom[k1][x] & BIT(t))) { c->j[c->n] = k1; c->x[c->n] = x; c->t[c->n] = t; c->n++; } }
    } else if (kind == 6) {
        int j = k1, jj = k2, e = k3;
        for (int x = 1; x < N; x++) { int x2 = md(x - e); if (!x2) continue;
            int a = s->asg[j][x], b = s->asg[jj][x2];
            if (a >= 0 && b >= 0) continue;
            if (a >= 0) { if ((s->dom[jj][x2] >> a) & 1) { c->j[c->n] = jj; c->x[c->n] = x2; c->t[c->n] = a; c->j2[c->n] = -1; c->n++; } }
            else if (b >= 0) { if ((s->dom[j][x] >> b) & 1) { c->j[c->n] = j; c->x[c->n] = x; c->t[c->n] = b; c->j2[c->n] = -1; c->n++; } }
            else { uint32_t m = s->dom[j][x] & s->dom[jj][x2];
                while (m) { int t = __builtin_ctz(m); m &= m - 1; c->j[c->n] = j; c->x[c->n] = x; c->t[c->n] = t; c->j2[c->n] = jj; c->x2[c->n] = x2; c->n++; } }
        }
    } else {
        for (int x = 1; x < N; x++) { int j = kind == 4 ? md(k2 + x) : md(KINV * (k2 + x));
            if (s->asg[j][x] < 0 && (s->dom[j][x] & BIT(k1))) { c->j[c->n] = j; c->x[c->n] = x; c->t[c->n] = k1; c->n++; } }
    }
    return c->n;
}

static void print_sol(const State *s) {
    printf("SOL N=%d k=%d psi:", N, K);
    for (int j = 0; j < N; j++) { printf(" |"); for (int x = 1; x < N; x++) printf(" %d", md(s->asg[j][x] + x)); }
    printf("\n"); fflush(stdout);
}

/* symmetry: after placing t in cell (0,1), remove values with r(u) < r(1) for units u */
static void symcut(State *s) {
    int v = md(s->asg[0][1] + 1);
    for (int u = 2; u < N; u++) { int iu = inv(u); if (iu < 0) continue;
        for (int t = 0; t < N; t++) if (md(md(t + u) * iu) < v) s->dom[0][u] &= ~BIT(t); }
}

static int apply(State *s, const Choice *c, int i) {
    if (!assign(s, c->j[i], c->x[i], c->t[i])) return 0;
    if (c->j2[i] >= 0 && !assign(s, c->j2[i], c->x2[i], c->t[i])) return 0;
    return 1;
}
static Choice *chs;
static void dfs(int d) {
    nodes++;
    State *s = &st[d];
    if (s->nasg == total_cells) {
        if (fullcheck(s)) { sols++; print_sol(s); }
        else { printf("BUG: leaf failed fullcheck\n"); fflush(stdout); }
        return;
    }
    Choice *c = &chs[d];
    if (!choose(s, c)) return;
    for (int i = 0; i < c->n; i++) {
        st[d + 1] = *s;
        if (apply(&st[d + 1], c, i)) dfs(d + 1);
    }
}

/* root: at depth 0 with SYM, branch on cell (0,1) */
static int root_children(State *s, Choice *c) {
    if (SYM) { c->n = 0; uint32_t m = s->dom[0][1];
        while (m) { int t = __builtin_ctz(m); m &= m - 1; c->j[c->n] = 0; c->x[c->n] = 1; c->t[c->n] = t; c->j2[c->n] = -1; c->n++; }
        return c->n; }
    return choose(s, c);
}

/* task enumeration */
static double probe_from(int d0);
static int ESTR = 0; static double est_sum = 0; static FILE *estfp;
static int D, P, PID;
static long long task_counter;
static char *done;
static char *want;  /* process only the numbers in the file given by env TASKS (all if unset) */
static FILE *dfp;
static unsigned long long pre_sols;
static void enum_tasks(int d) {
    State *s = &st[d];
    if (s->nasg == total_cells) { if (fullcheck(s)) { pre_sols++; print_sol(s); } return; }
    if (d == D) {
        long long id = task_counter++;
        if (ESTR) { double sm = 0; State save = st[d]; for (int r = 0; r < ESTR; r++) { st[d] = save; sm += probe_from(d); } st[d] = save; est_sum += sm / ESTR; fprintf(estfp, "%lld %.4e\n", id, sm / ESTR); return; }
        if (id % P == PID && !done[id] && (!want || want[id])) {
            unsigned long long n0 = nodes, s0 = sols;
            nodes = 0; sols = 0;
            dfs(d);
            fprintf(dfp, "%lld %llu %llu\n", id, nodes, sols); fflush(dfp);
            nodes += n0; sols += s0;
        }
        return;
    }
    Choice *c = &chs[d];
    int n = d == 0 ? root_children(s, c) : choose(s, c);
    for (int i = 0; i < n; i++) {
        st[d + 1] = *s;
        if (apply(&st[d + 1], c, i)) {
            if (d == 0 && SYM) symcut(&st[d + 1]);
            enum_tasks(d + 1);
        }
    }
}

/* Knuth estimate */
static unsigned long long rng = 88172645463325252ULL;
static unsigned long long xr(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }
static double probe_from(int d0) {
    double est = 1, w = 1; int d = d0;
    for (;;) {
        State *s = &st[d];
        if (s->nasg == total_cells) return est;
        Choice *c = &chs[d];
        int n = d == 0 ? root_children(s, c) : choose(s, c);
        /* count only the children that pass assign */
        static int ok[MAXC]; int m = 0;
        for (int i = 0; i < n; i++) { st[d + 1] = *s; if (apply(&st[d + 1], c, i)) ok[m++] = i; }
        if (m == 0) return est;
        int i = ok[xr() % m];
        w *= m; est += w;
        st[d + 1] = *s; apply(&st[d + 1], c, i);
        if (d == 0 && SYM) symcut(&st[d + 1]);
        d++;
    }
}
static double probe(void) { init(&st[0]); return probe_from(0); }

int main(int argc, char **argv) {
#ifdef _WIN32
    SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS);
#endif
    if (argc < 5) { fprintf(stderr, "usage\n"); return 2; }
    N = atoi(argv[1]); K = md(atoi(argv[2])); SYM = atoi(argv[3]); if (getenv("NOKEY")) USEKEY = 0;
    KINV = inv(K);
    if (KINV < 0 || inv(md(1 - K)) < 0) { fprintf(stderr, "k and 1-k must be units\n"); return 2; }
    total_cells = N * (N - 1);
    st = malloc(sizeof(State) * (total_cells + 3));
    chs = malloc(sizeof(Choice) * (total_cells + 3));
    if (!strcmp(argv[4], "estT")) { D = atoi(argv[5]); ESTR = atoi(argv[6]); estfp = fopen(argv[7], "w"); P = 1; PID = 0; done = calloc(1 << 24, 1);
        init(&st[0]); enum_tasks(0); fclose(estfp); printf("estT N=%d k=%d D=%d R=%d tasks=%lld total=%.4e\n", N, K, D, ESTR, task_counter, est_sum); return 0; }
    if (!strcmp(argv[4], "est")) {
        int R = atoi(argv[5]); rng ^= (unsigned long long)atoi(argv[6]) * 2654435761ULL;
        double sum = 0, mx = 0;
        for (int r = 0; r < R; r++) { double e = probe(); sum += e; if (e > mx) mx = e; }
        printf("est N=%d k=%d sym=%d probes=%d mean=%.3e max=%.3e\n", N, K, SYM, R, sum / R, mx);
        return 0;
    }
    D = atoi(argv[4]); P = atoi(argv[5]); PID = atoi(argv[6]);
    const char *df = argv[7];
    done = calloc(1 << 24, 1);
    FILE *f = fopen(df, "r");
    if (f) { long long id; unsigned long long a, b; while (fscanf(f, "%lld %llu %llu", &id, &a, &b) == 3) if (id < (1 << 24)) done[id] = 1; fclose(f); }
    const char *tf = getenv("TASKS");
    if (tf) { want = calloc(1 << 24, 1); FILE *g = fopen(tf, "r"); long long id; while (g && fscanf(g, "%lld", &id) == 1) if (id < (1 << 24)) want[id] = 1; if (g) fclose(g); }
    dfp = fopen(df, "a");
    init(&st[0]);
    nodes = 0; sols = 0;
    enum_tasks(0);
    printf("finished N=%d k=%d sym=%d D=%d P=%d p=%d tasks_total=%lld nodes_this_run=%llu sols_this_run=%llu pre_sols=%llu\n",
           N, K, SYM, D, P, PID, task_counter, nodes, sols, pre_sols);
    return 0;
}
