/* flipsearch.c -- counterexample search beyond the exhaustive census.
 *
 * Targets (T is a simple triangulation of the torus):
 *   A  : T is (0,1,1,1)-colorable  (every colour class induces max degree <= d_i).
 *   V  : vertex reading of the matching conjecture: some induced matching M,
 *        |M| <= 3, with chi(T - V(M)) <= 4.  False for K7 and every T containing
 *        K7, so the search for V is run on K7-free (optionally 4-connected) T.
 *   E  : edge reading: some matching M, |M| <= 3, with chi(T - E(M)) <= 4, i.e.
 *        a 4-colouring whose monochromatic edges form a matching of size <= 3.
 *
 * Modes
 *   sample : Metropolis chain of diagonal flips with energy
 *            E(T) = -(b4*#deg4 + b5*#deg5 + bk*#K5) ; every --thin flips the
 *            current T is evaluated for A, V, E.
 *   climb  : simulated annealing over flips, maximising a hardness score for
 *            one target (see score_* below); restarts from fresh random T.
 *   --start6 K : climb restarts from the 6-regular C_n(1,2,3)-type triangulation
 *            (hardest known for E) followed by K-1 random flips.
 *   sixreg : every 6-regular torus triangulation (quotient of the triangular
 *            lattice by a sublattice of index n) for n in [--nmin, --n].
 *
 * Constraints kept along the chain: simple, min degree >= --mindeg (default 4:
 * a vertex of degree 3 is reducible for all three targets, so a minimal
 * counterexample has min degree >= 4), optionally --4c (4-connected) and
 * --k7free.
 *
 * Every (0,1,1,1) and every chi <= 4 decision is computed twice: by the
 * bitset solver below and by dc_solve() from census/dcsolve.c (PR 4).  A
 * disagreement aborts the run.  Candidates (any target failing, or a solver
 * hitting its node limit) are appended to <out>.cand.txt for independent
 * verification by verify_candidates.py.  Nothing printed here is a proof.
 */
#define DC_LIBRARY
#include "../census/dcsolve.c"

#include <stdint.h>
#include <math.h>
#include <time.h>

typedef uint64_t set;
#define BIT(i) (((set)1) << (i))
#define POP(x) __builtin_popcountll(x)
#define CTZ(x) __builtin_ctzll(x)

/* ------------------------------------------------------------------ RNG */
static uint64_t rng_s = 88172645463325252ULL;
static uint64_t rnd(void) { rng_s ^= rng_s << 13; rng_s ^= rng_s >> 7; rng_s ^= rng_s << 17; return rng_s * 2685821657736338717ULL; }
static int rndi(int k) { return (int)(rnd() % (uint64_t)k); }
static double rndu(void) { return (rnd() >> 11) * (1.0 / 9007199254740992.0); }

/* --------------------------------------------------------- triangulation */
typedef struct {
    int n;
    int deg[MAXN];
    int rot[MAXN][MAXN];
    set adj[MAXN];
} Tri;

static int posof(const Tri *t, int u, int v)
{
    for (int i = 0; i < t->deg[u]; i++) if (t->rot[u][i] == v) return i;
    return -1;
}
static void rot_remove(Tri *t, int u, int v)
{
    int p = posof(t, u, v);
    for (int i = p; i < t->deg[u] - 1; i++) t->rot[u][i] = t->rot[u][i + 1];
    t->deg[u]--;
}
/* insert z into rot[a] between the cyclically adjacent p and q */
static void rot_insert_between(Tri *t, int a, int p, int q, int z)
{
    int d = t->deg[a], pp = posof(t, a, p), pq = posof(t, a, q), at;
    if ((pp + 1) % d == pq) at = pp + 1; else at = pq + 1;
    for (int i = d; i > at; i--) t->rot[a][i] = t->rot[a][i - 1];
    t->rot[a][at] = z;
    t->deg[a]++;
}
#define SUCC(t, u, i) ((t)->rot[u][((i) + 1) % (t)->deg[u]])
#define PRED(t, u, i) ((t)->rot[u][((i) + (t)->deg[u] - 1) % (t)->deg[u]])

static void tri_k7(Tri *t)
{
    static const int off[6] = {1, 3, 2, 6, 4, 5};
    memset(t, 0, sizeof *t);
    t->n = 7;
    for (int i = 0; i < 7; i++) {
        t->deg[i] = 6;
        for (int j = 0; j < 6; j++) { t->rot[i][j] = (i + off[j]) % 7; t->adj[i] |= BIT((i + off[j]) % 7); }
    }
}

/* insert a new vertex into the face (u, rot[u][i], rot[u][i+1]) */
static void tri_insert(Tri *t, int u, int i)
{
    int v = t->rot[u][i], w = SUCC(t, u, i), z = t->n++;
    rot_insert_between(t, u, v, w, z);
    rot_insert_between(t, v, u, w, z);
    rot_insert_between(t, w, u, v, z);
    t->deg[z] = 3; t->rot[z][0] = u; t->rot[z][1] = v; t->rot[z][2] = w;
    t->adj[z] = BIT(u) | BIT(v) | BIT(w);
    t->adj[u] |= BIT(z); t->adj[v] |= BIT(z); t->adj[w] |= BIT(z);
}

/* flip edge u - rot[u][i]; returns 0 if not allowed */
static int can_flip(const Tri *t, int u, int i, int mindeg)
{
    int v = t->rot[u][i], w = SUCC(t, u, i), x = PRED(t, u, i);
    if (w == x) return 0;
    if (t->adj[w] & BIT(x)) return 0;
    if (t->deg[u] - 1 < mindeg || t->deg[v] - 1 < mindeg) return 0;
    if (t->deg[w] + 1 >= MAXN || t->deg[x] + 1 >= MAXN) return 0;
    return 1;
}
/* performs the flip; returns the new edge (w,x) in *nw,*nx */
static void do_flip(Tri *t, int u, int i, int *nw, int *nx)
{
    int v = t->rot[u][i], w = SUCC(t, u, i), x = PRED(t, u, i);
    rot_remove(t, u, v); rot_remove(t, v, u);
    rot_insert_between(t, w, u, v, x);
    rot_insert_between(t, x, u, v, w);
    t->adj[u] &= ~BIT(v); t->adj[v] &= ~BIT(u);
    t->adj[w] |= BIT(x); t->adj[x] |= BIT(w);
    *nw = w; *nx = x;
}
static void undo_flip(Tri *t, int w, int x)
{
    int a, b;
    do_flip(t, w, posof(t, w, x), &a, &b);
}

/* rotation-system sanity: simple, 3n edges, every angle a triangle, and the
 * face-orientation rule w = succ_u(v)  =>  succ_v(w) = u  (orientable). */
static int tri_check(const Tri *t)
{
    int m2 = 0;
    for (int u = 0; u < t->n; u++) {
        set s = 0;
        for (int i = 0; i < t->deg[u]; i++) {
            int v = t->rot[u][i];
            if (v == u || (s & BIT(v))) return 0;
            s |= BIT(v);
            int w = SUCC(t, u, i);
            if (!(t->adj[v] & BIT(w))) return 0;
            int pv = posof(t, v, w);
            if (pv < 0 || SUCC(t, v, pv) != u) return 0;
        }
        if (s != t->adj[u]) return 0;
        m2 += t->deg[u];
    }
    return m2 == 6 * t->n;
}

static void tri_print(FILE *f, const Tri *t)
{
    fprintf(f, "%d ", t->n);
    for (int u = 0; u < t->n; u++) {
        if (u) fputc(',', f);
        for (int i = 0; i < t->deg[u]; i++) {
            int v = t->rot[u][i];
            fputc(v < 26 ? 'a' + v : 'A' + v - 26, f);
        }
    }
}

/* ------------------------------------------------------ graph features */
static set allv(int n) { return n == 64 ? ~(set)0 : BIT(n) - 1; }

static int connected_without(const Tri *t, set rm)
{
    set all = allv(t->n) & ~rm;
    if (!all) return 1;
    set reach = BIT(CTZ(all)), fr = reach;
    while (fr) {
        set nf = 0;
        while (fr) { int v = CTZ(fr); fr &= fr - 1; nf |= t->adj[v]; }
        nf &= all & ~reach;
        reach |= nf; fr = nf;
    }
    return reach == all;
}
/* separating 3-cycles (on the torus every 3-cut is a 3-cycle; full_4conn
 * re-checks all triples without using that fact) */
static int sep_triangles(const Tri *t, int stop_at_one)
{
    int c = 0;
    for (int x = 0; x < t->n; x++) {
        set s = t->adj[x] & ~(BIT(x + 1) - 1);
        while (s) {
            int y = CTZ(s); s &= s - 1;
            set r = t->adj[x] & t->adj[y] & ~(BIT(y + 1) - 1);
            while (r) {
                int z = CTZ(r); r &= r - 1;
                if (!connected_without(t, BIT(x) | BIT(y) | BIT(z))) { c++; if (stop_at_one) return c; }
            }
        }
    }
    return c;
}
static int full_4conn(const Tri *t)
{
    int n = t->n;
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) for (int c = b + 1; c < n; c++)
        if (!connected_without(t, BIT(a) | BIT(b) | BIT(c))) return 0;
    return 1;
}
/* number of k-cliques (k <= 7), cand = common neighbourhood restricted to larger labels */
static long cliques_rec(const Tri *t, set cand, int need)
{
    if (need == 0) return 1;
    long c = 0;
    while (cand) {
        int v = CTZ(cand); cand &= cand - 1;
        if (POP(cand) + 1 < need) break;
        c += cliques_rec(t, cand & t->adj[v], need - 1);
    }
    return c;
}
static long count_cliques(const Tri *t, int k) { return cliques_rec(t, allv(t->n), k); }
static int has_k7(const Tri *t) { return count_cliques(t, 7) > 0; }

/* ---------------------------------------------- generic colouring solver
 * k colours, defects d[c], optional cap on the total number of
 * monochromatic edges (monocap < 0: none), optional precolouring, restricted
 * to the vertex set `active`.  MRV branching; colours of equal defect are
 * introduced in order unless a precolouring is given. */
static struct {
    int n, k, d[MAXK], monocap, monoused, symm, induced;
    set monoV;            /* endpoints of monochromatic edges (induced mode) */
    const set *adj;
    set colset[MAXK];
    int col[MAXN], used[MAXK], grp_prev[MAXK];
    long long nodes, limit; int hit;
} G;

static int g_adm(int v, int c)
{
    set s = G.adj[v] & G.colset[c];
    int cs = POP(s);
    if (cs > G.d[c]) return 0;
    if (G.monocap >= 0 && G.monoused + cs > G.monocap) return 0;
    if (G.induced && cs == 1) {          /* new mono edge v-u must not touch the others */
        int u = CTZ(s);
        if ((G.adj[v] | G.adj[u] | BIT(v) | BIT(u)) & G.monoV) return 0;
    }
    if (G.symm && G.grp_prev[c] >= 0 && G.used[G.grp_prev[c]] == 0) return 0;
    while (s) { int u = CTZ(s); s &= s - 1; if (POP(G.adj[u] & G.colset[c]) + 1 > G.d[c]) return 0; }
    return 1;
}
static void g_set(int v, int c) { set s0 = G.adj[v] & G.colset[c]; if (G.induced && s0) G.monoV |= BIT(v) | s0; G.monoused += POP(s0); G.col[v] = c; G.colset[c] |= BIT(v); G.used[c]++; }
static void g_unset(int v) { int c = G.col[v]; G.colset[c] &= ~BIT(v); G.used[c]--; G.col[v] = -1; set s0 = G.adj[v] & G.colset[c]; if (G.induced && s0) G.monoV &= ~(BIT(v) | s0); G.monoused -= POP(s0); }

static int g_search(set unc)
{
    if (!unc) return 1;
    if (G.limit > 0 && G.nodes >= G.limit) { G.hit = 1; return 0; }
    G.nodes++;
    int best = -1, bc = MAXK + 1, bd = -1;
    set s = unc;
    while (s) {
        int v = CTZ(s); s &= s - 1;
        int a = 0;
        for (int c = 0; c < G.k; c++) a += g_adm(v, c);
        if (a == 0) return 0;
        set colored = 0; for (int c = 0; c < G.k; c++) colored |= G.colset[c];
        int cd = POP(G.adj[v] & colored);
        if (a < bc || (a == bc && cd > bd)) { best = v; bc = a; bd = cd; }
    }
    for (int c = 0; c < G.k; c++) {
        if (!g_adm(best, c)) continue;
        g_set(best, c);
        if (g_search(unc & ~BIT(best))) return 1;
        g_unset(best);
        if (G.hit) return 0;
    }
    return 0;
}
/* returns 1 feasible, 0 infeasible, -1 node limit */
static int g_induced_next = 0;   /* set to 1 right before a gsolve call: mono edges must form an induced matching */
static int gsolve(const Tri *t, set active, int k, const int *d, int monocap, const int *pre,
                  long long limit, int *col_out, long long *nodes_out)
{
    int induced = g_induced_next; g_induced_next = 0;
    static set adjr[MAXN];
    memset(&G, 0, sizeof G);
    for (int v = 0; v < t->n; v++) adjr[v] = t->adj[v] & active;
    G.n = t->n; G.k = k; G.induced = induced; G.monocap = monocap; G.adj = adjr; G.limit = limit; G.symm = (pre == NULL);
    for (int c = 0; c < k; c++) {
        G.d[c] = d[c]; G.grp_prev[c] = -1;
        for (int c2 = c - 1; c2 >= 0; c2--) if (d[c2] == d[c]) { G.grp_prev[c] = c2; break; }
    }
    for (int v = 0; v < t->n; v++) G.col[v] = -1;
    set unc = active;
    if (pre) for (int v = 0; v < t->n; v++) if (pre[v] >= 0 && (active & BIT(v))) {
        if (!g_adm(v, pre[v])) { if (nodes_out) *nodes_out = 0; return 0; }
        g_set(v, pre[v]); unc &= ~BIT(v);
    }
    int r = g_search(unc);
    if (nodes_out) *nodes_out = G.nodes;
    if (r && col_out) for (int v = 0; v < t->n; v++) col_out[v] = G.col[v];
    return r ? 1 : (G.hit ? -1 : 0);
}

/* independent check of a colouring (no shared code with the solver) */
static int check_col(const Tri *t, set active, const int *d, int monocap, const int *col)
{
    int mono = 0;
    for (int v = 0; v < t->n; v++) {
        if (!(active & BIT(v))) continue;
        if (col[v] < 0) return 0;
        int same = 0;
        for (int i = 0; i < t->deg[v]; i++) {
            int u = t->rot[v][i];
            if ((active & BIT(u)) && col[u] == col[v]) { same++; if (u > v) mono++; }
        }
        if (same > d[col[v]]) return 0;
    }
    return monocap < 0 || mono <= monocap;
}

/* independent check: monochromatic edges of col form an induced matching of T */
static int check_induced_mono(const Tri *t, const int *col)
{
    int eu[64 * 3], ev[64 * 3], m = 0;
    for (int u = 0; u < t->n; u++) for (int i = 0; i < t->deg[u]; i++) {
        int v = t->rot[u][i];
        if (v > u && col[u] == col[v]) { eu[m] = u; ev[m] = v; m++; }
    }
    for (int a = 0; a < m; a++) for (int b = a + 1; b < m; b++) {
        int x[2] = {eu[a], ev[a]}, y[2] = {eu[b], ev[b]};
        for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++)
            if (x[i] == y[j] || (t->adj[x[i]] & BIT(y[j]))) return 0;
    }
    return 1;
}

static const int D0111[4] = {0, 1, 1, 1}, D0000[4] = {0, 0, 0, 0}, D1111[4] = {1, 1, 1, 1};
static long long g_limit = 200000000LL;
static char g_target = 'A';
#define O_target_is(ch) (g_target == (ch))
static long long n_crosscheck = 0;

static void die(const char *msg, const Tri *t)
{
    fprintf(stderr, "FATAL: %s\n", msg);
    tri_print(stderr, t); fputc('\n', stderr);
    exit(3);
}

/* decision with cross-check against census/dcsolve.c; whole graph only */
static int decide_crosschecked(const Tri *t, const int *d, long long *nodes)
{
    int col[MAXN], col2[MAXN], off[MAXN + 1], nb[MAXN * MAXN], m = 0;
    int r = gsolve(t, allv(t->n), 4, d, -1, NULL, g_limit, col, nodes);
    off[0] = 0;
    for (int v = 0; v < t->n; v++) { for (int i = 0; i < t->deg[v]; i++) nb[m++] = t->rot[v][i]; off[v + 1] = m; }
    long long n2;
    int r2 = dc_solve(t->n, off, nb, 4, d, col2, g_limit, &n2);
    n_crosscheck++;
    if (r == 1 && !check_col(t, allv(t->n), d, -1, col)) die("invalid colouring from gsolve", t);
    if (r2 == 1 && !check_col(t, allv(t->n), d, -1, col2)) die("invalid colouring from dc_solve", t);
    if (r >= 0 && r2 >= 0 && r != r2) die("gsolve and dc_solve disagree", t);
    if (r < 0 && r2 >= 0) return r2;
    return r;
}

/* ----------------------------------------------------------- targets */
typedef struct {
    int A;            /* 1 colourable, 0 not, -1 undecided */
    long long Anodes;
    int chi4;         /* 1 if chi <= 4 */
    int chiknown;
    int k7;           /* contains K7 */
    int mv;           /* min |M| vertex reading (4 = none <= 3), -1 skipped (K7) */
    int mvwit;        /* number of witnesses at level mv (if counted) */
    int me;           /* min |M| edge reading (4 = none) */
    int mc;           /* min |M| contraction reading: chi(T/M) <= 4, M induced (4 = none) */
    int mcwit;
    int mewit;
    int undecided;    /* some solve hit the node limit */
} Eval;

static int edges_of(const Tri *t, int *eu, int *ev)
{
    int m = 0;
    for (int u = 0; u < t->n; u++) { set s = t->adj[u] & ~(BIT(u + 1) - 1); while (s) { int v = CTZ(s); s &= s - 1; eu[m] = u; ev[m] = v; m++; } }
    return m;
}

/* vertex reading for |M| = 1..3; counts witnesses up to cap (cap 1: stop at first) */
static int vertex_level(const Tri *t, int *wit, int cap, int *undec)
{
    int eu[3 * MAXN], ev[3 * MAXN], m = edges_of(t, eu, ev);
    set all = allv(t->n);
    set cov[3 * MAXN], nbh[3 * MAXN];
    for (int i = 0; i < m; i++) { cov[i] = BIT(eu[i]) | BIT(ev[i]); nbh[i] = cov[i] | t->adj[eu[i]] | t->adj[ev[i]]; }
    int col[MAXN];
    for (int k = 1; k <= 3; k++) {
        int w = 0, undec0 = *undec;
        for (int a = 0; a < m && w < cap; a++) {
            if (k == 1) {
                int r = gsolve(t, all & ~cov[a], 4, D0000, -1, NULL, g_limit, col, NULL);
                if (r < 0) (*undec)++;
                if (r == 1) { if (!check_col(t, all & ~cov[a], D0000, -1, col)) die("bad vertex-1 col", t); w++; }
                continue;
            }
            for (int b = a + 1; b < m && w < cap; b++) {
                if (nbh[a] & cov[b]) continue;                 /* not induced / not disjoint */
                if (k == 2) {
                    set act = all & ~(cov[a] | cov[b]);
                    int r = gsolve(t, act, 4, D0000, -1, NULL, g_limit, col, NULL);
                    if (r < 0) (*undec)++;
                    if (r == 1) { if (!check_col(t, act, D0000, -1, col)) die("bad vertex-2 col", t); w++; }
                    continue;
                }
                for (int c = b + 1; c < m && w < cap; c++) {
                    if ((nbh[a] | nbh[b]) & cov[c]) continue;
                    set act = all & ~(cov[a] | cov[b] | cov[c]);
                    int r = gsolve(t, act, 4, D0000, -1, NULL, g_limit, col, NULL);
                    if (r < 0) (*undec)++;
                    if (r == 1) { if (!check_col(t, act, D0000, -1, col)) die("bad vertex-3 col", t); w++; }
                }
            }
        }
        if (w > 0) { *wit = w; return k; }
        if (*undec > undec0) { *wit = 0; return -1; }   /* some M of size k undecided */
    }
    *wit = 0;
    return 4;
}

static int edge_level(const Tri *t, int count_wit, int *wit, int *undec)
{
    int col[MAXN];
    set all = allv(t->n);
    for (int k = 1; k <= 3; k++) {
        int r = gsolve(t, all, 4, D1111, k, NULL, g_limit, col, NULL);
        if (r < 0) { (*undec)++; *wit = 0; return -1; }   /* level k undecided: minimum unknown */
        if (r == 1) {
            if (!check_col(t, all, D1111, k, col)) die("bad edge-reading col", t);
            *wit = 1;
            if (count_wit) {      /* number of edges that are monochromatic in some such colouring */
                int eu[3 * MAXN], ev[3 * MAXN], m = edges_of(t, eu, ev), pre[MAXN], w = 0;
                for (int v = 0; v < t->n; v++) pre[v] = -1;
                for (int i = 0; i < m; i++) {
                    pre[eu[i]] = 0; pre[ev[i]] = 0;
                    if (gsolve(t, all, 4, D1111, k, pre, g_limit, NULL, NULL) == 1) w++;
                    pre[eu[i]] = -1; pre[ev[i]] = -1;
                }
                *wit = w;
            }
            return k;
        }
    }
    *wit = 0;
    return 4;
}

/* contraction reading: a 4-colouring whose monochromatic edges form an induced
 * matching of size <= k  <=>  chi(T/M) <= 4 for an induced matching M, |M| <= k */
static int contraction_level(const Tri *t, int count_wit, int *wit, int *undec)
{
    int col[MAXN];
    set all = allv(t->n);
    for (int k = 1; k <= 3; k++) {
        g_induced_next = 1;
        int r = gsolve(t, all, 4, D1111, k, NULL, g_limit, col, NULL);
        if (r < 0) { (*undec)++; *wit = 0; return -1; }   /* level k undecided: minimum unknown */
        if (r == 1) {
            if (!check_col(t, all, D1111, k, col) || !check_induced_mono(t, col)) die("bad contraction-reading col", t);
            *wit = 1;
            if (count_wit) {
                int eu[3 * MAXN], ev[3 * MAXN], m = edges_of(t, eu, ev), pre[MAXN], w = 0;
                for (int v = 0; v < t->n; v++) pre[v] = -1;
                for (int i = 0; i < m; i++) {
                    pre[eu[i]] = 0; pre[ev[i]] = 0;
                    g_induced_next = 1;
                    if (gsolve(t, all, 4, D1111, k, pre, g_limit, NULL, NULL) == 1) w++;
                    pre[eu[i]] = -1; pre[ev[i]] = -1;
                }
                *wit = w;
            }
            return k;
        }
    }
    *wit = 0;
    return 4;
}

static void evaluate(const Tri *t, int want_A, int want_M, int count_wit, Eval *e)
{
    memset(e, 0, sizeof *e);
    e->A = 1; e->mv = -1; e->me = -1; e->mc = -1;
    e->k7 = has_k7(t);
    if (want_A) {
        e->A = decide_crosschecked(t, D0111, &e->Anodes);
        if (e->A < 0) e->undecided++;
    }
    if (want_M) {
        long long nn;
        int r = decide_crosschecked(t, D0000, &nn);
        if (r < 0) e->undecided++;
        e->chi4 = (r == 1); e->chiknown = 1;
        if (r == 1) { e->mv = e->k7 ? -1 : 0; e->me = 0; e->mc = 0; }
        else {
            if (!e->k7) e->mv = vertex_level(t, &e->mvwit, count_wit ? 100000 : 1, &e->undecided);
            e->me = edge_level(t, count_wit && O_target_is('E'), &e->mewit, &e->undecided);
            e->mc = contraction_level(t, count_wit && O_target_is('C'), &e->mcwit, &e->undecided);
        }
    }
}

/* rigidity scores (larger = more constrained = closer to a counterexample) */
static const int D0011[4] = {0, 0, 1, 1}, D011[3] = {0, 1, 1};
/* (0,1,1,1) hardness: forced single assignments and forced monochromatic edges
 * that are impossible, plus failures of the stronger vectors (0,0,1,1), (0,1,1) */
static int rigA_last[4];
static int rigidity_A(const Tri *t)
{
    int pre[MAXN], r1 = 0, r2 = 0, s1 = 0, s2 = 0;
    set all = allv(t->n);
    for (int v = 0; v < t->n; v++) pre[v] = -1;
    for (int v = 0; v < t->n; v++) for (int c = 0; c <= 1; c++) {
        pre[v] = c;
        if (gsolve(t, all, 4, D0111, -1, pre, g_limit, NULL, NULL) != 1) r1++;
        pre[v] = -1;
    }
    int eu[3 * MAXN], ev[3 * MAXN], m = edges_of(t, eu, ev);
    static const int pa[4] = {1, 1, 0, 1}, pb[4] = {1, 2, 1, 0};   /* mono d=1, two d=1 colours, 0-1, 1-0 */
    for (int i = 0; i < m; i++) for (int j = 0; j < 4; j++) {
        pre[eu[i]] = pa[j]; pre[ev[i]] = pb[j];
        if (gsolve(t, all, 4, D0111, -1, pre, g_limit, NULL, NULL) != 1) r2++;
        pre[eu[i]] = -1; pre[ev[i]] = -1;
    }
    s1 = gsolve(t, all, 4, D0011, -1, NULL, g_limit, NULL, NULL) != 1;
    s2 = gsolve(t, all, 3, D011, -1, NULL, g_limit, NULL, NULL) != 1;
    rigA_last[0] = r1; rigA_last[1] = r2; rigA_last[2] = s1; rigA_last[3] = s2;
    return r1 + r2 + t->n * (s1 + s2);
}
/* pairs at distance 2 that cannot get the same colour in a proper 4-colouring */
static int rigidity_4(const Tri *t)
{
    int pre[MAXN], r = 0;
    for (int v = 0; v < t->n; v++) pre[v] = -1;
    for (int u = 0; u < t->n; u++) {
        set d2 = 0, s = t->adj[u];
        while (s) { int x = CTZ(s); s &= s - 1; d2 |= t->adj[x]; }
        d2 &= ~t->adj[u] & ~(BIT(u + 1) - 1);
        while (d2) {
            int w = CTZ(d2); d2 &= d2 - 1;
            pre[u] = 0; pre[w] = 0;
            if (gsolve(t, allv(t->n), 4, D0000, -1, pre, g_limit, NULL, NULL) != 1) r++;
            pre[u] = -1; pre[w] = -1;
        }
    }
    return r;
}

/* ------------------------------------------------------------ options */
static struct {
    int n, nmin, mindeg, fourc, k7free, steps, thin, restarts, rows, rig;
    double b4, b5, bk, T0, T1;
    char mode[16], target, out[512];
    uint64_t seed;
    double seconds;
    int start6;
} O = { .n = 20, .mindeg = 4, .steps = 100000, .thin = 50, .restarts = 1, .T0 = 2.0, .T1 = 0.05,
        .mode = "sample", .target = 'A', .out = "flipsearch", .seed = 1 };

static FILE *fcand;
static time_t t_start;
static int out_of_time(void) { return O.seconds > 0 && difftime(time(NULL), t_start) >= O.seconds; }
static long long n_cand = 0;

static void save_candidate(const char *why, const Tri *t, const Eval *e)
{
    n_cand++;
    fprintf(fcand, "%s\t", why);
    tri_print(fcand, t);
    fprintf(fcand, "\tA=%d chi4=%d k7=%d mv=%d me=%d mc=%d undecided=%d seed=%llu\n",
            e->A, e->chi4, e->k7, e->mv, e->me, e->mc, e->undecided, (unsigned long long)O.seed);
    fflush(fcand);
    fprintf(stderr, "CANDIDATE (%s) n=%d\n", why, t->n);
}
static void check_candidate(const Tri *t, const Eval *e)
{
    if (e->A == 0) save_candidate("A_infeasible", t, e);
    if (e->mv == 4) save_candidate(O.fourc ? "V_cex_4conn" : "V_cex_K7free", t, e);
    if (e->me == 4) save_candidate("E_cex", t, e);
    if (e->mc == 4 && !e->k7) save_candidate(O.fourc ? "C_cex_4conn" : "C_cex_K7free", t, e);
    if (e->undecided) save_candidate("undecided", t, e);
}

/* constraint violations: number of low-degree vertices, separating triangles, K7s */
static int violations(const Tri *t)
{
    int v = 0;
    for (int u = 0; u < t->n; u++) if (t->deg[u] < O.mindeg) v++;
    if (O.fourc) v += sep_triangles(t, 0);
    if (O.k7free) v += (int)count_cliques(t, 7);
    return v;
}
static int feasible_now(const Tri *t)
{
    for (int u = 0; u < t->n; u++) if (t->deg[u] < O.mindeg) return 0;
    if (O.fourc && sep_triangles(t, 1)) return 0;
    if (O.k7free && has_k7(t)) return 0;
    return 1;
}

/* random flip respecting the given min degree */
static int random_flip(Tri *t, int mindeg, int *w, int *x)
{
    for (int tries = 0; tries < 1000; tries++) {
        int u = rndi(t->n), i = rndi(t->deg[u]);
        if (can_flip(t, u, i, mindeg)) { do_flip(t, u, i, w, x); return 1; }
    }
    return 0;
}

static int build_sixreg(Tri *t, int a, int b, int c);
/* random T on n vertices satisfying the constraints */
static void random_tri(Tri *t, int n)
{
    if (O.start6) {                 /* C_n(1,2,3)-type 6-regular start, then a few random flips */
        if (!build_sixreg(t, n, 2, 1)) die("start6: C_n(1,2,3) not simple", t);
        int w, x;
        for (int s = 0; s < O.start6 - 1; s++) {
            if (!random_flip(t, O.mindeg, &w, &x)) break;
            if (!feasible_now(t)) undo_flip(t, w, x);
        }
        return;
    }
    for (;;) {
        tri_k7(t);
        while (t->n < n) { int u = rndi(t->n); tri_insert(t, u, rndi(t->deg[u])); }
        int w, x;
        for (int s = 0; s < 50 * n; s++) random_flip(t, 3, &w, &x);
        int V = violations(t);
        for (long it = 0; V > 0 && it < 200000; it++) {
            if (!random_flip(t, 3, &w, &x)) break;
            int V2 = violations(t);
            if (V2 <= V || rndu() < 0.02) V = V2; else undo_flip(t, w, x);
        }
        if (V == 0) break;
        fprintf(stderr, "restart random_tri (violations %d)\n", V);
    }
    if (!tri_check(t)) die("tri_check failed after random_tri", t);
}

static double energy(const Tri *t)
{
    int c4 = 0, c5 = 0;
    for (int u = 0; u < t->n; u++) { c4 += t->deg[u] == 4; c5 += t->deg[u] == 5; }
    double E = -(O.b4 * c4 + O.b5 * c5);
    if (O.bk != 0) E -= O.bk * count_cliques(t, 5);
    return E;
}

/* -------------------------------------------------------- statistics */
static struct {
    long long evals, A[3], mv[6], me[6], mc[6], mck7[6], chi4[2], k7, fourc, mind[8], undec;
    long long Anodes_max; double Anodes_sum;
} ST;
static void stat_add(const Tri *t, const Eval *e)
{
    ST.evals++;
    ST.A[e->A + 1]++;
    if (e->mv >= 0 || e->k7) ST.mv[e->mv + 1]++;   /* -1 without K7 = undecided (counted in undecided) */
    if (e->me >= 0) ST.me[e->me + 1]++;
    if (e->mc >= 0) ST.mc[e->mc + 1]++;
    if (e->k7) ST.mck7[e->mc + 1]++;
    if (e->chiknown) ST.chi4[e->chi4]++;
    ST.k7 += e->k7;
    int md = MAXN; for (int u = 0; u < t->n; u++) if (t->deg[u] < md) md = t->deg[u];
    ST.mind[md < 7 ? md : 7]++;
    ST.undec += e->undecided != 0;
    ST.Anodes_sum += e->Anodes; if (e->Anodes > ST.Anodes_max) ST.Anodes_max = e->Anodes;
}
static void stat_print(FILE *f, double secs)
{
    fprintf(f, "{\"mode\":\"%s\",\"n\":%d,\"seed\":%llu,\"mindeg\":%d,\"fourc\":%d,\"k7free\":%d,"
               "\"b4\":%g,\"b5\":%g,\"bk\":%g,\"target\":\"%c\",\"evals\":%lld,"
               "\"A\":{\"infeasible\":%lld,\"feasible\":%lld,\"undecided\":%lld},"
               "\"chi_le_4\":%lld,\"chi_ge_5\":%lld,\"contains_K7\":%lld,"
               "\"vertex_minM\":{\"skipped_K7\":%lld,\"0\":%lld,\"1\":%lld,\"2\":%lld,\"3\":%lld,\"none\":%lld},"
               "\"edge_minM\":{\"0\":%lld,\"1\":%lld,\"2\":%lld,\"3\":%lld,\"none\":%lld},"
               "\"contraction_minM\":{\"0\":%lld,\"1\":%lld,\"2\":%lld,\"3\":%lld,\"none\":%lld,\"none_containing_K7\":%lld},"
               "\"min_degree\":{\"3\":%lld,\"4\":%lld,\"5\":%lld,\"6\":%lld},"
               "\"A_nodes_mean\":%.2f,\"A_nodes_max\":%lld,\"undecided\":%lld,\"candidates\":%lld,"
               "\"crosschecks\":%lld,\"seconds\":%.1f}\n",
            O.mode, O.n, (unsigned long long)O.seed, O.mindeg, O.fourc, O.k7free, O.b4, O.b5, O.bk, O.target, ST.evals,
            ST.A[1], ST.A[2], ST.A[0], ST.chi4[1], ST.chi4[0], ST.k7,
            ST.mv[0], ST.mv[1], ST.mv[2], ST.mv[3], ST.mv[4], ST.mv[5],
            ST.me[1], ST.me[2], ST.me[3], ST.me[4], ST.me[5],
            ST.mc[1], ST.mc[2], ST.mc[3], ST.mc[4], ST.mc[5], ST.mck7[5],
            ST.mind[3], ST.mind[4], ST.mind[5], ST.mind[6],
            ST.evals ? ST.Anodes_sum / ST.evals : 0.0, ST.Anodes_max, ST.undec, n_cand, n_crosscheck, secs);
}

/* ------------------------------------------------------------- modes */
static void run_sample(void)
{
    Tri t; Eval e; int w, x;
    random_tri(&t, O.n);
    double E = energy(&t);
    for (long s = 1; O.seconds > 0 ? 1 : s <= O.steps; s++) {
        if (O.seconds > 0 && s % 4096 == 0 && out_of_time()) break;
        if (random_flip(&t, O.mindeg, &w, &x)) {
            if (!feasible_now(&t)) undo_flip(&t, w, x);
            else {
                double E2 = energy(&t);
                if (E2 <= E || rndu() < exp(E - E2)) E = E2; else undo_flip(&t, w, x);
            }
        }
        if (s % O.thin == 0) {
            evaluate(&t, 1, 1, 0, &e);
            stat_add(&t, &e);
            check_candidate(&t, &e);
            if (O.rows) {
                int md = MAXN, c4 = 0, c5 = 0;
                for (int u = 0; u < t.n; u++) { if (t.deg[u] < md) md = t.deg[u]; c4 += t.deg[u] == 4; c5 += t.deg[u] == 5; }
                printf("row\t%ld\t%d\t%d\t%d\t%d\t%lld\t%d\t%d\t%d\n", s, md, c4, c5, e.A, e.Anodes, e.chi4, e.mv, e.me);
            }
        }
    }
    if (!tri_check(&t)) die("tri_check failed at end of chain", &t);
}

/* hardness score for the chosen target (maximise); returns 1e9 for a counterexample */
static double score(const Tri *t, Eval *e)
{
    if (O.target == 'A') {
        evaluate(t, 1, 0, 0, e);
        if (e->A == 0) return 1e9;
        return rigidity_A(t) + 0.01 * log1p((double)e->Anodes);
    }
    evaluate(t, 0, 1, 1, e);
    int lev = (O.target == 'V') ? e->mv : (O.target == 'C') ? e->mc : e->me;
    int wit = (O.target == 'V') ? e->mvwit : (O.target == 'C') ? e->mcwit : e->mewit;
    if (lev == 4) return 1e9;
    if (lev < 0) return -1e9;                    /* contains K7 (excluded) */
    if (lev == 0) return rigidity_4(t);
    return 1000.0 * lev + (1000.0 - (wit < 1000 ? wit : 999));
}

static void run_climb(void)
{
    Tri t, best; Eval e;
    double gbest = -1e18;
    for (int r = 0; O.seconds > 0 ? !out_of_time() : r < O.restarts; r++) {
        random_tri(&t, O.n);
        double S = score(&t, &e), rb = S;
        best = t;
        for (long s = 0; s < O.steps && S < 1e9; s++) {
            if ((s & 63) == 0 && out_of_time()) break;
            double T = O.T0 * pow(O.T1 / O.T0, (double)s / O.steps);
            int w, x;
            if (!random_flip(&t, O.mindeg, &w, &x)) continue;
            if (!feasible_now(&t)) { undo_flip(&t, w, x); continue; }
            double S2 = score(&t, &e);
            stat_add(&t, &e);
            check_candidate(&t, &e);
            if (S2 >= S || rndu() < exp((S2 - S) / T)) {
                S = S2;
                if (S > rb) { rb = S; best = t; }
            } else undo_flip(&t, w, x);
        }
        if (!tri_check(&best)) die("tri_check failed (climb best)", &best);
        Eval eb; double sb = score(&best, &eb);
        printf("best\t%d\t%c\t%.3f\t", r, O.target, sb);
        tri_print(stdout, &best);
        printf("\tA=%d chi4=%d mv=%d(%d) me=%d(%d) mc=%d(%d) 4c=%d rigA=%d,%d,%d,%d\n", eb.A, eb.chi4, eb.mv, eb.mvwit, eb.me, eb.mewit, eb.mc, eb.mcwit, full_4conn(&best),
               rigA_last[0], rigA_last[1], rigA_last[2], rigA_last[3]);
        fflush(stdout);
        if (sb > gbest) gbest = sb;
    }
}

/* 6-regular torus triangulation Z^2 / L, L with HNF basis (a,0),(b,c), n = a*c;
 * returns 0 if not simple */
static int build_sixreg(Tri *t, int a, int b, int c)
{
    static const int dx[6] = {1, 0, -1, -1, 0, 1}, dy[6] = {0, 1, 1, 0, -1, -1};
    memset(t, 0, sizeof *t); t->n = a * c;
    for (int y = 0; y < c; y++) for (int x = 0; x < a; x++) {
        int v = y * a + x;
        t->deg[v] = 6;
        for (int j = 0; j < 6; j++) {
            int X = x + dx[j], Y = y + dy[j];
            int q = (Y >= 0) ? Y / c : -((-Y + c - 1) / c);
            Y -= q * c; X -= q * b;
            X = ((X % a) + a) % a;
            int u = Y * a + X;
            if (u == v || (t->adj[v] & BIT(u))) return 0;
            t->rot[v][j] = u; t->adj[v] |= BIT(u);
        }
    }
    return tri_check(t);
}

static void run_sixreg(void)
{
    for (int n = O.nmin; n <= O.n; n++) {
        long lat = 0, simple = 0;
        for (int a = 1; a <= n; a++) {
            if (n % a) continue;
            int c = n / a;
            for (int b = 0; b < a; b++) {
                lat++;
                Tri t;
                if (!build_sixreg(&t, a, b, c)) continue;
                simple++;
                Eval e;
                evaluate(&t, 1, 1, 0, &e);
                stat_add(&t, &e);
                check_candidate(&t, &e);
                if (!e.chi4 || O.rows) {
                    printf("sixreg\tn=%d\ta=%d b=%d c=%d\tA=%d chi4=%d k7=%d mv=%d me=%d mc=%d 4c=%d\t", n, a, b, c, e.A, e.chi4, e.k7, e.mv, e.me, e.mc, !sep_triangles(&t, 1));
                    tri_print(stdout, &t); putchar('\n');
                }
            }
        }
        fprintf(stderr, "sixreg n=%d lattices=%ld simple=%ld\n", n, lat, simple);
    }
}

/* evaluate graphs given as surftri -a lines on stdin (validation against the census) */
static void run_stdin(void)
{
    char line[8192];
    long bad = 0;
    while (fgets(line, sizeof line, stdin)) {
        char *p = line; int n = (int)strtol(p, &p, 10);
        if (n < 4 || n > 63) continue;
        while (*p == ' ') p++;
        Tri t; memset(&t, 0, sizeof t); t.n = n;
        for (int v = 0; v < n; v++) {
            while ((*p >= 'a' && *p <= 'z') || (*p >= 'A' && *p <= 'Z')) {
                int u = (*p >= 'a') ? *p - 'a' : *p - 'A' + 26; p++;
                t.rot[v][t.deg[v]++] = u; t.adj[v] |= BIT(u);
            }
            if (*p == ',') p++;
        }
        if (!tri_check(&t)) bad++;
        if (O.fourc && (sep_triangles(&t, 1) || !full_4conn(&t))) continue;
        Eval e;
        evaluate(&t, 1, 1, 0, &e);
        stat_add(&t, &e);
        check_candidate(&t, &e);
    }
    fprintf(stderr, "stdin: %ld graphs failed tri_check\n", bad);
}

/* certify mode: for each input line (any tab-separated field of the form
 * "n rot,rot,..."), print the minimum k <= 3 for the edge/contraction reading
 * (a 4-colouring whose monochromatic edges form a matching of size k, i.e.
 * chi(T/M) <= 4 with M = those edges), the matching and the colouring:
 *   alpha TAB k TAB u-v;u-v;... TAB colour digits
 * Minimality of k is by exhaustive search of every smaller k (UNKNOWN never
 * printed as a certificate: such lines get k = -1). */
static void run_certify(void)
{
    static char line[16384];
    while (fgets(line, sizeof line, stdin)) {
        char *f = line, *alpha = NULL;
        line[strcspn(line, "\r\n")] = 0;
        for (;;) {
            char *tab = strchr(f, '\t');
            char *q = f; while (*q >= '0' && *q <= '9') q++;
            if (q > f && *q == ' ') { alpha = f; if (tab) *tab = 0; break; }
            if (!tab) break;
            f = tab + 1;
        }
        if (!alpha) continue;
        char *p = alpha; int n = (int)strtol(p, &p, 10);
        if (n < 4 || n > 52) continue;
        while (*p == ' ') p++;
        Tri t; memset(&t, 0, sizeof t); t.n = n;
        for (int v = 0; v < n; v++) {
            while ((*p >= 'a' && *p <= 'z') || (*p >= 'A' && *p <= 'Z')) {
                int u = (*p >= 'a') ? *p - 'a' : *p - 'A' + 26; p++;
                t.rot[v][t.deg[v]++] = u; t.adj[v] |= BIT(u);
            }
            if (*p == ',') p++;
        }
        if (!tri_check(&t)) { printf("%s\tNOT_A_TORUS_TRIANGULATION\n", alpha); continue; }
        int col[MAXN], k, found = -1;
        set all = allv(n);
        for (k = 0; k <= 3; k++) {
            int r = (k == 0) ? gsolve(&t, all, 4, D0000, -1, NULL, g_limit, col, NULL)
                             : gsolve(&t, all, 4, D1111, k, NULL, g_limit, col, NULL);
            if (r < 0) break;
            if (r == 1) { found = k; break; }
        }
        if (found < 0 || !check_col(&t, all, D1111, found, col)) { printf("%s\t-1\t-\t-\n", alpha); continue; }
        printf("%s\t%d\t", alpha, found);
        int first = 1;
        for (int u = 0; u < n; u++) for (int i = 0; i < t.deg[u]; i++) {
            int v = t.rot[u][i];
            if (v > u && col[u] == col[v]) { printf("%s%d-%d", first ? "" : ";", u, v); first = 0; }
        }
        if (first) putchar('-');
        putchar('\t');
        for (int v = 0; v < n; v++) putchar('0' + col[v]);
        putchar('\n');
    }
}

int main(int argc, char **argv)
{
    for (int i = 1; i < argc; i++) {
        char *a = argv[i], *v = (i + 1 < argc) ? argv[i + 1] : "";
#define OPT(name) (!strcmp(a, name) && (i++, 1))
        if (OPT("--n")) O.n = atoi(v);
        else if (OPT("--nmin")) O.nmin = atoi(v);
        else if (OPT("--seed")) O.seed = strtoull(v, NULL, 10);
        else if (OPT("--mode")) snprintf(O.mode, sizeof O.mode, "%s", v);
        else if (OPT("--target")) O.target = v[0];
        else if (OPT("--mindeg")) O.mindeg = atoi(v);
        else if (OPT("--steps")) O.steps = atoi(v);
        else if (OPT("--thin")) O.thin = atoi(v);
        else if (OPT("--restarts")) O.restarts = atoi(v);
        else if (OPT("--b4")) O.b4 = atof(v);
        else if (OPT("--b5")) O.b5 = atof(v);
        else if (OPT("--bk")) O.bk = atof(v);
        else if (OPT("--T0")) O.T0 = atof(v);
        else if (OPT("--T1")) O.T1 = atof(v);
        else if (OPT("--limit")) g_limit = atoll(v);
        else if (OPT("--start6")) O.start6 = atoi(v);
        else if (OPT("--seconds")) O.seconds = atof(v);
        else if (OPT("--out")) snprintf(O.out, sizeof O.out, "%s", v);
        else if (!strcmp(a, "--4c")) O.fourc = 1;
        else if (!strcmp(a, "--k7free")) O.k7free = 1;
        else if (!strcmp(a, "--rows")) O.rows = 1;
        else { fprintf(stderr, "unknown option %s\n", a); return 2; }
    }
    if (O.n < 7 || O.n > 63) { fprintf(stderr, "--n must be in 7..63\n"); return 2; }
    if (O.nmin == 0) O.nmin = O.n;
    g_target = O.target;
    rng_s ^= O.seed * 0x9E3779B97F4A7C15ULL; if (!rng_s) rng_s = 1;
    for (int i = 0; i < 10; i++) rnd();
    if ((O.target == 'V' || O.target == 'C') && !strcmp(O.mode, "climb")) O.k7free = 1;
    char path[600];
    snprintf(path, sizeof path, "%s.cand.txt", O.out);
    fcand = fopen(path, "a");
    if (!fcand) { perror(path); return 2; }
    Tri k7; tri_k7(&k7);
    if (!tri_check(&k7)) die("K7 rotation system inconsistent", &k7);
    clock_t c0 = clock();
    t_start = time(NULL);
    if (!strcmp(O.mode, "sample")) run_sample();
    else if (!strcmp(O.mode, "climb")) run_climb();
    else if (!strcmp(O.mode, "sixreg")) run_sixreg();
    else if (!strcmp(O.mode, "stdin")) run_stdin();
    else if (!strcmp(O.mode, "certify")) run_certify();
    else { fprintf(stderr, "unknown mode\n"); return 2; }
    snprintf(path, sizeof path, "%s.summary.json", O.out);
    FILE *fs = fopen(path, "w");
    stat_print(fs ? fs : stdout, (double)(clock() - c0) / CLOCKS_PER_SEC);
    if (fs) fclose(fs);
    stat_print(stderr, (double)(clock() - c0) / CLOCKS_PER_SEC);
    return 0;
}
