/* dcsolve.c - exact backtracking decision procedure for (d_1,...,d_k)-colorability.
 *
 * A (d_1,...,d_k)-coloring of G is a map phi: V(G) -> {0,...,k-1} such that
 * every vertex v has at most d_{phi(v)} neighbours of its own color.
 *
 * The search is complete: it returns FEASIBLE with a coloring, INFEASIBLE after
 * exhausting the search tree, or UNKNOWN if the node limit was reached (never
 * read as infeasible).  Pruning:
 *   - a vertex v may take color c only if, counting the already colored
 *     neighbours, v still has at most d_c neighbours of color c and every
 *     colored neighbour of color c stays within d_c;
 *   - dynamic ordering: branch on an uncolored vertex with the fewest
 *     admissible colors (ties: more colored neighbours, then smaller index);
 *     a vertex with no admissible color closes the branch;
 *   - colors with equal defect are interchangeable, so within a group of equal
 *     defects the colors are introduced in increasing order.
 * Colorings found by this program are re-checked by verify_certificates.py,
 * which shares no code with it.
 *
 * Library use (ctypes):   int dc_solve(n, off, nb, k, d, col_out, node_limit, nodes_out)
 * Stand-alone use:        surftri -a 12 1 | ./dcsolve 0,1,1,1 0,0,1,2
 *   prints per input line one token per defect vector: the coloring as digits,
 *   'I' (infeasible) or 'U' (node limit reached).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXN 64
#define MAXK 9

typedef struct {
    int n, k;
    const int *off, *nb;
    int d[MAXK];
    int col[MAXN];
    int cnt[MAXN][MAXK];     /* cnt[v][c] = colored neighbours of v with color c */
    int used[MAXK];          /* number of vertices currently colored c */
    int grp_prev[MAXK];      /* previous color with the same defect, or -1 */
    long long nodes, limit;
    int hit_limit;
} S;

static int admissible(const S *s, int v, int c)
{
    if (s->cnt[v][c] > s->d[c]) return 0;
    if (s->grp_prev[c] >= 0 && s->used[s->grp_prev[c]] == 0) return 0;
    for (int j = s->off[v]; j < s->off[v + 1]; j++) {
        int u = s->nb[j];
        if (s->col[u] == c && s->cnt[u][c] + 1 > s->d[c]) return 0;
    }
    return 1;
}

static void assign(S *s, int v, int c)
{
    s->col[v] = c; s->used[c]++;
    for (int j = s->off[v]; j < s->off[v + 1]; j++) s->cnt[s->nb[j]][c]++;
}

static void unassign(S *s, int v)
{
    int c = s->col[v];
    for (int j = s->off[v]; j < s->off[v + 1]; j++) s->cnt[s->nb[j]][c]--;
    s->used[c]--; s->col[v] = -1;
}

static int search(S *s, int left)
{
    if (left == 0) return 1;
    if (s->limit > 0 && s->nodes >= s->limit) { s->hit_limit = 1; return 0; }
    s->nodes++;
    int best = -1, bestcnt = MAXK + 1, bestdeg = -1;
    for (int v = 0; v < s->n; v++) {
        if (s->col[v] >= 0) continue;
        int a = 0, cd = 0;
        for (int c = 0; c < s->k; c++) a += admissible(s, v, c);
        if (a == 0) return 0;
        for (int c = 0; c < s->k; c++) cd += s->cnt[v][c];
        if (a < bestcnt || (a == bestcnt && cd > bestdeg)) { best = v; bestcnt = a; bestdeg = cd; }
    }
    for (int c = 0; c < s->k; c++) {
        if (!admissible(s, best, c)) continue;
        assign(s, best, c);
        if (search(s, left - 1)) return 1;
        unassign(s, best);
        if (s->hit_limit) return 0;
    }
    return 0;
}

/* returns 1 feasible (col_out filled), 0 infeasible, -1 node limit reached, -2 bad input */
int dc_solve(int n, const int *off, const int *nb, int k, const int *d,
             int *col_out, long long node_limit, long long *nodes_out)
{
    static S s;  /* not re-entrant; one solve per process at a time */
    if (n < 0 || n > MAXN || k < 1 || k > MAXK) return -2;
    memset(&s, 0, sizeof s);
    s.n = n; s.k = k; s.off = off; s.nb = nb; s.limit = node_limit;
    for (int c = 0; c < k; c++) {
        s.d[c] = d[c];
        s.grp_prev[c] = -1;
        for (int c2 = c - 1; c2 >= 0; c2--)
            if (d[c2] == d[c]) { s.grp_prev[c] = c2; break; }
    }
    for (int v = 0; v < n; v++) s.col[v] = -1;
    int r = search(&s, n);
    if (nodes_out) *nodes_out = s.nodes;
    if (r) { for (int v = 0; v < n; v++) col_out[v] = s.col[v]; return 1; }
    return s.hit_limit ? -1 : 0;
}

#ifndef DC_LIBRARY
/* stand-alone driver for surftri -a lines */
int main(int argc, char **argv)
{
    int nvec = argc - 1, k[16], d[16][MAXK];
    long long limit = 0;
    if (nvec < 1 || nvec > 16) { fprintf(stderr, "usage: dcsolve D1 [D2 ...]  (e.g. 0,0,1,2)\n"); return 1; }
    for (int i = 0; i < nvec; i++) {
        char *p = argv[i + 1]; k[i] = 0;
        while (*p) { d[i][k[i]++] = (int)strtol(p, &p, 10); if (*p == ',') p++; }
    }
    char line[4096];
    int off[MAXN + 1], nb[MAXN * MAXN], col[MAXN];
    long long cnt[16][3] = {{0}};
    while (fgets(line, sizeof line, stdin)) {
        char *p = line; int n = (int)strtol(p, &p, 10);
        if (n <= 0 || n > 26) continue;
        while (*p == ' ') p++;
        int m = 0; off[0] = 0;
        for (int v = 0; v < n; v++) {
            while (*p >= 'a' && *p <= 'z') nb[m++] = *p++ - 'a';
            off[v + 1] = m;
            if (*p == ',') p++;
        }
        for (int i = 0; i < nvec; i++) {
            int r = dc_solve(n, off, nb, k[i], d[i], col, limit, NULL);
            if (i) putchar(' ');
            if (r == 1) { for (int v = 0; v < n; v++) putchar('0' + col[v]); cnt[i][0]++; }
            else if (r == 0) { putchar('I'); cnt[i][1]++; }
            else { putchar('U'); cnt[i][2]++; }
        }
        putchar('\n');
    }
    for (int i = 0; i < nvec; i++)
        fprintf(stderr, "%s: FEASIBLE %lld INFEASIBLE %lld UNKNOWN %lld\n", argv[i + 1], cnt[i][0], cnt[i][1], cnt[i][2]);
    return 0;
}
#endif
