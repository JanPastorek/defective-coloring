/*
 * dcfast: fast (d_1,...,d_k)-coloring of the graphs in a `surftri -a` stream.
 *
 * A (d_1,...,d_k)-coloring of G is a map phi: V(G) -> {0,...,k-1} such that
 * every vertex v has at most d_{phi(v)} neighbours of its own colour.
 *
 * For every input graph and every defect vector it runs a pipeline of stages
 * and prints, per defect vector, one token
 *
 *     <stage><coloring>     e.g.  L0123012...   (a coloring was found)
 *     I                     exhaustive search proved that no coloring exists
 *     U                     no stage decided the instance (never a success)
 *
 * where <stage> is
 *     G  the greedy coloring was already valid (no local-search step)
 *     W  the previous graph's coloring (warm start) was already valid
 *     L  local search (greedy start, or warm start, then tabu min-conflicts)
 *     E  exact backtracking search (complete, value-symmetry breaking)
 *
 * Tokens of one graph are separated by a tab, one line per input graph, in
 * input order.  Every coloring is re-checked by an independent routine before
 * it is printed; a failed check aborts the program.
 *
 *   dcfast [-m METHOD] [-s SEED] [-n NODE_LIMIT] [-t LS_STEPS] D1 [D2 ...]
 *
 *   METHOD   exact     : E only
 *            ls        : L (greedy start), then E on failure      (default)
 *            warm      : W/L from previous graph's coloring, then E
 *            lsonly    : L only (U on failure; for measuring the LS rate)
 *   D        a defect vector such as 0,0,1,2
 *
 * Statistics go to standard error at the end.
 */
#include <time.h>
#include "dc_search.h"

#define MAXD 64
#define MAXLINE 4096

/* --------------------------------------------------------------------- */

enum { M_EXACT, M_LS, M_WARM, M_LSONLY };

int main(int argc, char **argv)
{
    int method = M_LS, ls_steps = -1;
    long seed = 1;
    dc_node_limit = 100000000L;
    int nd = 0;
    static int D[MAXD][DC_MAXK], DK[MAXD];
    for (int a = 1; a < argc; ++a) {
        if (!strcmp(argv[a], "-m") && a + 1 < argc) {
            const char *m = argv[++a];
            if (!strcmp(m, "exact")) method = M_EXACT;
            else if (!strcmp(m, "ls")) method = M_LS;
            else if (!strcmp(m, "warm")) method = M_WARM;
            else if (!strcmp(m, "lsonly")) method = M_LSONLY;
            else { fprintf(stderr, "unknown method %s\n", m); return 1; }
        } else if (!strcmp(argv[a], "-s") && a + 1 < argc) seed = atol(argv[++a]);
        else if (!strcmp(argv[a], "-n") && a + 1 < argc) dc_node_limit = atol(argv[++a]);
        else if (!strcmp(argv[a], "-t") && a + 1 < argc) ls_steps = atoi(argv[++a]);
        else {
            if (nd >= MAXD) return 1;
            int k = 0;
            char *p = argv[a];
            while (*p) {
                if (k >= DC_MAXK) { fprintf(stderr, "too many colours\n"); return 1; }
                D[nd][k++] = (int)strtol(p, &p, 10);
                if (*p == ',') ++p; else if (*p) { fprintf(stderr, "bad vector %s\n", argv[a]); return 1; }
            }
            DK[nd++] = k;
        }
    }
    if (nd == 0) { fprintf(stderr, "usage: dcfast [-m exact|ls|warm|lsonly] [-s seed] [-n nodes] [-t steps] D...\n"); return 1; }
    dc_rng ^= (unsigned long long)seed * 0x9E3779B97F4A7C15ULL;

    static char line[MAXLINE];
    static int prev[MAXD][DC_MAXN], prevn[MAXD];
    long cnt[MAXD][7] = {{0}};      /* W L E I U | exact calls | G */
    long ngraphs = 0;
    clock_t t0 = clock();
    int col[DC_MAXN];
    char out[MAXD * (DC_MAXN + 4)];
    while (fgets(line, sizeof line, stdin)) {
        if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
        if (!dc_parse_line(line)) { fprintf(stderr, "parse error at graph %ld\n", ngraphs); return 3; }
        ngraphs++;
        char *o = out;
        for (int q = 0; q < nd; ++q) {
            DC_K = DK[q];
            memcpy(dc_dv, D[q], DC_K * sizeof(int));
            int steps = ls_steps > 0 ? ls_steps : 50 * dc_n;
            char tag = 'U';
            int ok = 0;
            if (method == M_WARM && prevn[q] == dc_n) {
                memcpy(col, prev[q], dc_n * sizeof(int));
                int r = dc_local_search(col, 1, steps);
                if (r) { ok = 1; tag = r == 2 ? 'W' : 'L'; }
            }
            if (!ok && (method == M_LS || method == M_LSONLY || (method == M_WARM && prevn[q] != dc_n))) {
                int r = dc_local_search(col, 0, steps);
                if (r) { ok = 1; tag = r == 2 ? 'G' : 'L'; }
            }
            if (!ok && method != M_LSONLY) {
                cnt[q][5]++;
                int r = dc_exact(col);
                if (r == 1) { ok = 1; tag = 'E'; }
                else if (r == 0) tag = 'I';
            }
            if (ok) {
                if (!dc_valid(col)) { fprintf(stderr, "internal error: invalid coloring at graph %ld\n", ngraphs - 1); return 4; }
                memcpy(prev[q], col, dc_n * sizeof(int));
                prevn[q] = dc_n;
            }
            cnt[q][tag == 'G' ? 6 : tag == 'W' ? 0 : tag == 'L' ? 1 : tag == 'E' ? 2 : tag == 'I' ? 3 : 4]++;
            if (q) *o++ = '\t';
            *o++ = tag;
            if (ok) for (int v = 0; v < dc_n; ++v) *o++ = (char)('0' + col[v]);
        }
        *o++ = '\n';
        fwrite(out, 1, o - out, stdout);
    }
    double secs = (double)(clock() - t0) / CLOCKS_PER_SEC;
    fprintf(stderr, "{\"graphs\": %ld, \"cpu_s\": %.3f, \"ls_steps\": %ld, \"vectors\": [", ngraphs, secs, dc_ls_steps_total);
    for (int q = 0; q < nd; ++q) {
        fprintf(stderr, "%s{\"defects\": \"", q ? ", " : "");
        for (int i = 0; i < DK[q]; ++i) fprintf(stderr, "%s%d", i ? "," : "", D[q][i]);
        fprintf(stderr, "\", \"G\": %ld, \"W\": %ld, \"L\": %ld, \"E\": %ld, \"I\": %ld, \"U\": %ld, \"exact_calls\": %ld}",
                cnt[q][6], cnt[q][0], cnt[q][1], cnt[q][2], cnt[q][3], cnt[q][4], cnt[q][5]);
    }
    fprintf(stderr, "]}\n");
    return 0;
}
