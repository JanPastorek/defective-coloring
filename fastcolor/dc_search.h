/*
 * dc_search.h: the search routines shared by dcfast.c (stream checker) and
 * surftri/plugin_dcolor.c (parent-coloring inheritance inside surftri).
 * Everything is static and prefixed dc_ / DC_ so that it can be included in
 * surftri.c without name clashes.
 */
#ifndef DC_SEARCH_H
#define DC_SEARCH_H
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DC_MAXN 52                 /* labels a..z then A..Z */
#define DC_MAXK 8

static int dc_n;                     /* number of vertices */
static int dc_deg[DC_MAXN];
static int dc_adj[DC_MAXN][DC_MAXN];

static int DC_K;                     /* number of colours of the current vector */
static int dc_dv[DC_MAXK];              /* defects of the current vector */

/* --------------------------------------------------------------------- */
/* parsing                                                                */

static __attribute__((unused)) int dc_parse_line(const char *s)
{
    char *end;
    long nn = strtol(s, &end, 10);
    if (end == s || nn < 1 || nn > DC_MAXN) return 0;
    dc_n = (int)nn;
    while (*end == ' ' || *end == '\t') ++end;
    int v = 0;
    dc_deg[0] = 0;
    for (const char *p = end; *p && *p != '\n' && *p != '\r'; ++p) {
        if (*p == ',') {
            if (++v >= dc_n) return 0;
            dc_deg[v] = 0;
        } else if ((*p >= 'a' && *p <= 'z') || (*p >= 'A' && *p <= 'Z')) {
            int u = *p >= 'a' ? *p - 'a' : *p - 'A' + 26;
            if (u >= dc_n || dc_deg[v] >= DC_MAXN) return 0;
            dc_adj[v][dc_deg[v]++] = u;
        } else return 0;
    }
    if (v != dc_n - 1) return 0;
    /* simple + symmetric */
    for (int a = 0; a < dc_n; ++a) {
        unsigned long long m = 0;
        for (int j = 0; j < dc_deg[a]; ++j) {
            int u = dc_adj[a][j];
            if (u == a || (m >> u & 1ULL)) return 0;
            m |= 1ULL << u;
            int ok = 0;
            for (int t = 0; t < dc_deg[u]; ++t) if (dc_adj[u][t] == a) { ok = 1; break; }
            if (!ok) return 0;
        }
    }
    return 1;
}

/* --------------------------------------------------------------------- */
/* independent check                                                      */

static __attribute__((unused)) int dc_valid(const int *c)
{
    for (int v = 0; v < dc_n; ++v) {
        if (c[v] < 0 || c[v] >= DC_K) return 0;
        int s = 0;
        for (int j = 0; j < dc_deg[v]; ++j) s += c[dc_adj[v][j]] == c[v];
        if (s > dc_dv[c[v]]) return 0;
    }
    return 1;
}

/* --------------------------------------------------------------------- */
/* random numbers (xorshift64*)                                           */

static unsigned long long dc_rng = 88172645463325252ULL;
static inline unsigned dc_rnd(unsigned m)
{
    dc_rng ^= dc_rng >> 12; dc_rng ^= dc_rng << 25; dc_rng ^= dc_rng >> 27;
    return (unsigned)((dc_rng * 2685821657736338717ULL) >> 33) % m;
}

/* --------------------------------------------------------------------- */
/* local search: tabu min-conflicts on                                    */
/*   cost = sum_v max(0, #same-coloured neighbours of v - d_{c(v)})       */

static int DC_S[DC_MAXN][DC_MAXK];         /* DC_S[v][i] = #neighbours of v coloured i */

static inline int dc_ex(int s, int d) { return s > d ? s - d : 0; }

/* change in cost if v moves from colour col[v] to b */
static int dc_delta(const int *col, int v, int b)
{
    int a = col[v];
    int d = dc_ex(DC_S[v][b], dc_dv[b]) - dc_ex(DC_S[v][a], dc_dv[a]);
    for (int j = 0; j < dc_deg[v]; ++j) {
        int u = dc_adj[v][j], cu = col[u];
        if (cu == a) d += dc_ex(DC_S[u][a] - 1, dc_dv[a]) - dc_ex(DC_S[u][a], dc_dv[a]);
        else if (cu == b) d += dc_ex(DC_S[u][b] + 1, dc_dv[b]) - dc_ex(DC_S[u][b], dc_dv[b]);
    }
    return d;
}

static void dc_move(int *col, int v, int b)
{
    int a = col[v];
    for (int j = 0; j < dc_deg[v]; ++j) {
        int u = dc_adj[v][j];
        DC_S[u][a]--; DC_S[u][b]++;
    }
    col[v] = b;
}

static long dc_ls_steps_total;

/* returns 2 if the start coloring is dc_valid, 1 if local search made it
   dc_valid, 0 on failure; col holds the coloring */
static int dc_local_search(int *col, int warm, int maxsteps)
{
    static int order[DC_MAXN];
    memset(DC_S, 0, sizeof DC_S);
    if (warm) {
        for (int v = 0; v < dc_n; ++v)
            for (int j = 0; j < dc_deg[v]; ++j) DC_S[v][col[dc_adj[v][j]]]++;
    } else {
        /* greedy: vertices by decreasing degree; least added cost, prefer
           colours with small defect (keeps big classes for later) */
        for (int v = 0; v < dc_n; ++v) order[v] = v;
        for (int i = 1; i < dc_n; ++i) {
            int x = order[i], j = i;
            while (j > 0 && dc_deg[order[j - 1]] < dc_deg[x]) { order[j] = order[j - 1]; --j; }
            order[j] = x;
        }
        for (int v = 0; v < dc_n; ++v) col[v] = -1;
        for (int t = 0; t < dc_n; ++t) {
            int v = order[t], best = -1, bc = 1 << 30;
            for (int b = 0; b < DC_K; ++b) {
                /* cost of v itself plus overload created at neighbours */
                int c = dc_ex(DC_S[v][b], dc_dv[b]);
                for (int j = 0; j < dc_deg[v]; ++j) {
                    int u = dc_adj[v][j];
                    if (col[u] == b) c += dc_ex(DC_S[u][b] + 1, dc_dv[b]) - dc_ex(DC_S[u][b], dc_dv[b]);
                }
                if (c < bc) { bc = c; best = b; }
            }
            col[v] = best;
            for (int j = 0; j < dc_deg[v]; ++j) DC_S[dc_adj[v][j]][best]++;
        }
    }
    int cost = 0;
    for (int v = 0; v < dc_n; ++v) cost += dc_ex(DC_S[v][col[v]], dc_dv[col[v]]);
    if (cost == 0) return 2;          /* start coloring already dc_valid */

    static long tabu[DC_MAXN][DC_MAXK];
    memset(tabu, 0, sizeof tabu);
    int cand[DC_MAXN], nc;
    for (long it = 1; it <= maxsteps; ++it) {
        dc_ls_steps_total++;
        /* candidates: violated vertices and their same-coloured neighbours */
        unsigned long long m = 0;
        for (int v = 0; v < dc_n; ++v)
            if (DC_S[v][col[v]] > dc_dv[col[v]]) {
                m |= 1ULL << v;
                for (int j = 0; j < dc_deg[v]; ++j)
                    if (col[dc_adj[v][j]] == col[v]) m |= 1ULL << dc_adj[v][j];
            }
        nc = 0;
        for (int v = 0; v < dc_n; ++v) if (m >> v & 1ULL) cand[nc++] = v;
        int bd = 1 << 30, bv = -1, bb = -1, ties = 0;
        for (int t = 0; t < nc; ++t) {
            int v = cand[t];
            for (int b = 0; b < DC_K; ++b) {
                if (b == col[v]) continue;
                int d = dc_delta(col, v, b);
                if (tabu[v][b] >= it && cost + d > 0) continue; /* aspiration */
                if (d < bd) { bd = d; bv = v; bb = b; ties = 1; }
                else if (d == bd && dc_rnd(++ties) == 0) { bv = v; bb = b; }
            }
        }
        if (bv < 0) { /* everything tabu: random dc_move */
            bv = cand[dc_rnd(nc)];
            bb = (col[bv] + 1 + dc_rnd(DC_K - 1)) % DC_K;
            bd = dc_delta(col, bv, bb);
        }
        int a = col[bv];
        dc_move(col, bv, bb);
        cost += bd;
        tabu[bv][a] = it + 2 + dc_rnd(5);
        if (cost == 0) return 1;
    }
    return 0;
}

/* --------------------------------------------------------------------- */
/* dc_exact search: backtracking with a fail-first vertex choice and         */
/* value-symmetry breaking among colours that have the same defect.       */

static int dc_ecol[DC_MAXN];
static int DC_ES[DC_MAXN][DC_MAXK];
static long dc_nodes, dc_node_limit;
static int dc_aborted;
static int dc_used[DC_MAXK];

static inline int dc_allowed(int v, int i)
{
    if (DC_ES[v][i] > dc_dv[i]) return 0;
    for (int j = 0; j < dc_deg[v]; ++j) {
        int u = dc_adj[v][j];
        if (dc_ecol[u] == i && DC_ES[u][i] >= dc_dv[i]) return 0;
    }
    return 1;
}

/* symmetry: an unused colour i is tried only if it is the first unused
   colour among those with defect dc_dv[i] */
static inline int dc_sym_ok(int i)
{
    if (dc_used[i]) return 1;
    for (int j = 0; j < i; ++j)
        if (dc_dv[j] == dc_dv[i] && !dc_used[j]) return 0;
    return 1;
}

static int dc_dfs(int ncol)
{
    if (ncol == dc_n) return 1;
    if (++dc_nodes > dc_node_limit) { dc_aborted = 1; return 0; }
    int bv = -1, bcnt = DC_MAXK + 1, bsc = -1;
    for (int v = 0; v < dc_n; ++v) {
        if (dc_ecol[v] >= 0) continue;
        int cnt = 0, sc = 0;
        for (int i = 0; i < DC_K; ++i) cnt += dc_allowed(v, i);
        if (cnt == 0) return 0;
        for (int j = 0; j < dc_deg[v]; ++j) sc += dc_ecol[dc_adj[v][j]] >= 0;
        if (cnt < bcnt || (cnt == bcnt && sc > bsc)) { bcnt = cnt; bv = v; bsc = sc; }
    }
    int v = bv;
    for (int i = 0; i < DC_K; ++i) {
        if (!dc_sym_ok(i) || !dc_allowed(v, i)) continue;
        int wasused = dc_used[i];
        dc_ecol[v] = i; dc_used[i] = 1;
        for (int j = 0; j < dc_deg[v]; ++j) DC_ES[dc_adj[v][j]][i]++;
        if (dc_dfs(ncol + 1)) return 1;
        for (int j = 0; j < dc_deg[v]; ++j) DC_ES[dc_adj[v][j]][i]--;
        dc_ecol[v] = -1; dc_used[i] = wasused;
        if (dc_aborted) return 0;
    }
    return 0;
}

/* returns 1 = found (in col), 0 = proved none, -1 = node limit */
static int dc_exact(int *col)
{
    memset(DC_ES, 0, sizeof DC_ES);
    memset(dc_used, 0, sizeof dc_used);
    for (int v = 0; v < dc_n; ++v) dc_ecol[v] = -1;
    dc_nodes = 0; dc_aborted = 0;
    if (dc_dfs(0)) { memcpy(col, dc_ecol, dc_n * sizeof(int)); return 1; }
    return dc_aborted ? -1 : 0;
}


#endif
