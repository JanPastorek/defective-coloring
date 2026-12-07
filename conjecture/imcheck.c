/* imcheck.c -- fast checker for the induced-matching conjecture on
   toroidal triangulations (C companion of induced_matching.py).

   Reads graphs in surftri/plantri alphabetic format from stdin, one per line
   ("n adj_a,adj_b,..."), and for each graph finds the minimum k <= 3 for

     mode v (default): an induced matching M of T, |M| = k, with
                       chi(T - V(M)) <= 4;
     mode e (-e):      a matching M of T, |M| = k, with chi(T - E(M)) <= 4
                       (equivalently: a 4-colouring whose monochromatic edges
                       form a matching of size <= k).
     mode k (-k):      an induced matching M of T, |M| = k, with
                       chi(T / M) <= 4, where T / M contracts every edge of M
                       (equivalently: a 4-colouring whose monochromatic edges
                       form an induced matching of size <= k).

   Usage: imcheck [-e|-k] [-c certfile] [-x cexfile] [-t min3file] [-s summaryfile] [-l label]

   Certificates (-c): one line per graph,
       <alpha line> TAB <M as u-v;u-v or -> TAB <colour digit per vertex, '.' if deleted>
   or  <alpha line> TAB COUNTEREXAMPLE TAB -
   Vertices are 0-based in alpha order.  Check with verify_matching_certs.py.

   Graphs containing K7 are counted separately (field "contain_K7") in
   addition to the usual counts, so that "K7-free" statements can be read off
   the summary.  A graph that has no witness is written to -x (and stderr).

   The search is exhaustive backtracking (no heuristics that could miss a
   solution): vertices are coloured in a fixed order, colours are tried in
   increasing order with the usual "new colour at most max+1" symmetry
   breaking, which is complete for colourings. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXN 64
typedef uint64_t set;
#define BIT(i) (((set)1) << (i))

static int n;
static set adj[MAXN];
static int deg[MAXN];

/* ---------- colouring search with optional monochromatic matching -------- */

static int order[MAXN], nord;
static int col[MAXN];
static int monomate[MAXN];       /* -1 or the other end of a mono edge */
static int kmono, usedmono;
static int induced_mono;         /* contract mode: mono edges form an induced matching */
static set monoset;              /* endpoints of the mono edges so far */

static void
make_order(set active)
{
  /* greedy: next vertex = most neighbours already ordered, ties by degree */
  set done = 0;
  nord = 0;
  while (active & ~done)
    {
      int best = -1, bk = -1, bd = -1;
      set rest = active & ~done;
      while (rest)
        {
          int v = __builtin_ctzll(rest); rest &= rest - 1;
          int k = __builtin_popcountll(adj[v] & done);
          if (k > bk || (k == bk && deg[v] > bd)) { best = v; bk = k; bd = deg[v]; }
        }
      order[nord++] = best;
      done |= BIT(best);
    }
}

static set colset[4];  /* vertices coloured c so far */

static int
search(int idx, int maxc)
{
  int v, c, top;
  if (idx == nord) return 1;
  v = order[idx];
  top = maxc + 1 < 3 ? maxc + 1 : 3;
  for (c = 0; c <= top; ++c)
    {
      set hit = adj[v] & colset[c];
      int w = -1;
      if (hit)
        {
          if (hit & (hit - 1)) continue;             /* >= 2 same-colour nbrs */
          if (usedmono >= kmono) continue;
          w = __builtin_ctzll(hit);
          if (monomate[w] >= 0) continue;            /* w already has one */
          if (induced_mono && ((adj[v] | adj[w]) & monoset)) continue;  /* not induced */
          monomate[w] = v; monomate[v] = w; ++usedmono;
          monoset |= BIT(v) | BIT(w);
        }
      col[v] = c; colset[c] |= BIT(v);
      if (search(idx + 1, c > maxc ? c : maxc)) return 1;
      colset[c] &= ~BIT(v); col[v] = -1;
      if (w >= 0) { monomate[w] = -1; monomate[v] = -1; --usedmono; monoset &= ~(BIT(v) | BIT(w)); }
    }
  return 0;
}

/* colour G[active] with 4 colours, at most k monochromatic edges forming a
   matching.  Result in col[] (-1 for inactive) and monomate[]. */
static int
colour(set active, int k)
{
  int i;
  for (i = 0; i < n; ++i) { col[i] = -1; monomate[i] = -1; }
  colset[0] = colset[1] = colset[2] = colset[3] = 0;
  kmono = k; usedmono = 0; monoset = 0;
  make_order(active);
  return search(0, -1);
}

/* ---------- vertex mode: induced matchings ---------- */

static int eu[3 * MAXN * 2], ev[3 * MAXN * 2], ne;
static int Mu[3], Mv[3];

/* try all induced matchings of size exactly k containing edges with index
   >= start; S = covered vertices, N = S plus its neighbours */
static int
im_search(int k, int depth, int start, set S, set N)
{
  int i;
  if (depth == k)
    return colour(((n == 64) ? ~(set)0 : BIT(n) - 1) & ~S, 0);
  for (i = start; i < ne; ++i)
    {
      int u = eu[i], v = ev[i];
      if ((N & BIT(u)) || (N & BIT(v))) continue;   /* touches or adjacent */
      Mu[depth] = u; Mv[depth] = v;
      if (im_search(k, depth + 1, i + 1, S | BIT(u) | BIT(v),
                    N | BIT(u) | BIT(v) | adj[u] | adj[v]))
        return 1;
    }
  return 0;
}

/* ---------- K7 detection ---------- */

static int
has_clique(set cand, int need)
{
  if (need == 0) return 1;
  if (__builtin_popcountll(cand) < need) return 0;
  while (cand)
    {
      int v = __builtin_ctzll(cand); cand &= cand - 1;
      if (has_clique(cand & adj[v], need - 1)) return 1;
    }
  return 0;
}

/* ---------- main ---------- */

static int
parse(char *line)
{
  char *p = line;
  int i = 0;
  n = (int)strtol(p, &p, 10);
  if (n <= 0 || n > MAXN) return 0;
  while (*p == ' ') ++p;
  for (i = 0; i < n; ++i) { adj[i] = 0; deg[i] = 0; }
  i = 0;
  for (; *p && *p != '\n' && *p != '\r'; ++p)
    {
      if (*p == ',') { ++i; continue; }
      int j = *p - 'a';
      if (j < 0 || j >= n || i >= n) return 0;
      adj[i] |= BIT(j); adj[j] |= BIT(i);
    }
  ne = 0;
  for (i = 0; i < n; ++i)
    {
      deg[i] = __builtin_popcountll(adj[i]);
      set r = adj[i] & ~(BIT(i + 1) - 1);
      while (r) { int j = __builtin_ctzll(r); r &= r - 1; eu[ne] = i; ev[ne] = j; ++ne; }
    }
  return 1;
}

int
main(int argc, char *argv[])
{
  int emode = 0, i, k;   /* emode: 0 vertex, 1 edge, 2 contract */
  FILE *cf = NULL, *xf = NULL, *tf = NULL;   /* tf: certificate lines of graphs whose minimum |M| is 3 */
  const char *sumfile = NULL, *label = "";
  static char line[8192];
  long long graphs = 0, bymin[4] = {0, 0, 0, 0}, cex = 0, k7 = 0, k7cex = 0;
  long long bymin_k7free[4] = {0, 0, 0, 0};
  long long byn[MAXN + 1][6];
  clock_t t0 = clock();

  memset(byn, 0, sizeof byn);
  for (i = 1; i < argc; ++i)
    {
      if (!strcmp(argv[i], "-e")) emode = 1;
      else if (!strcmp(argv[i], "-k")) { emode = 2; induced_mono = 1; }
      else if (!strcmp(argv[i], "-c") && i + 1 < argc) cf = fopen(argv[++i], "w");
      else if (!strcmp(argv[i], "-x") && i + 1 < argc) xf = fopen(argv[++i], "a");
      else if (!strcmp(argv[i], "-t") && i + 1 < argc) tf = fopen(argv[++i], "a");
      else if (!strcmp(argv[i], "-s") && i + 1 < argc) sumfile = argv[++i];
      else if (!strcmp(argv[i], "-l") && i + 1 < argc) label = argv[++i];
      else { fprintf(stderr, "usage: imcheck [-e|-k] [-c cert] [-x cex] [-t min3file] [-s summary] [-l label]\n"); return 2; }
    }

  for (i = 1; i < argc; ++i)
    if ((!strcmp(argv[i], "-c") && !cf) || (!strcmp(argv[i], "-x") && !xf) || (!strcmp(argv[i], "-t") && !tf))
      { fprintf(stderr, "imcheck: cannot open %s\n", i + 1 < argc ? argv[i+1] : "?"); return 2; }

  while (fgets(line, sizeof line, stdin))
    {
      if (line[0] < '0' || line[0] > '9') continue;
      size_t L = strlen(line);
      while (L && (line[L-1] == '\n' || line[L-1] == '\r')) line[--L] = 0;
      if (!parse(line)) { fprintf(stderr, "bad line: %s\n", line); return 1; }
      ++graphs;
      int isk7 = has_clique(((n == 64) ? ~(set)0 : BIT(n) - 1), 7);
      if (isk7) ++k7;
      int found = -1;
      for (k = 0; k <= 3 && found < 0; ++k)
        {
          if (emode) { if (colour(((n == 64) ? ~(set)0 : BIT(n) - 1), k)) found = k; }
          else if (im_search(k, 0, 0, 0, 0)) found = k;
        }
      byn[n][0]++;
      if (found < 0)
        {
          ++cex; byn[n][5]++;
          if (isk7) ++k7cex;
          if (!xf) fprintf(stderr, "COUNTEREXAMPLE%s: %s\n", isk7 ? " (contains K7)" : "", line);
          if (xf) { fprintf(xf, "%s\n", line); fflush(xf); }
          if (cf) fprintf(cf, "%s\tCOUNTEREXAMPLE\t-\n", line);
          continue;
        }
      bymin[found]++; byn[n][1 + found]++;
      if (!isk7) bymin_k7free[found]++;
      for (int pass = 0; pass < 2; ++pass)
        {
          FILE *of = pass ? tf : cf;
          if (!of || (pass && found != 3)) continue;
          fprintf(of, "%s\t", line);
          if (emode)
            {
              int first = 1;
              for (i = 0; i < n; ++i)
                if (monomate[i] > i)
                  { fprintf(of, "%s%d-%d", first ? "" : ";", i, monomate[i]); first = 0; }
              if (first) fputc('-', of);
            }
          else if (found == 0) fputc('-', of);
          else
            for (i = 0; i < found; ++i)
              fprintf(of, "%s%d-%d", i ? ";" : "", Mu[i], Mv[i]);
          fputc('\t', of);
          for (i = 0; i < n; ++i) fputc(col[i] < 0 ? '.' : '0' + col[i], of);
          fputc('\n', of);
          if (pass) fflush(of);
        }
    }
  if (cf) fclose(cf);
  if (xf) fclose(xf);
  if (tf) fclose(tf);

  FILE *sf = sumfile ? fopen(sumfile, "w") : stderr;
  if (!sf) { fprintf(stderr, "imcheck: cannot open %s\n", sumfile); sf = stderr; }
  fprintf(sf, "{\"label\": \"%s\", \"mode\": \"%s\", \"graphs\": %lld, "
          "\"by_min_M\": {\"0\": %lld, \"1\": %lld, \"2\": %lld, \"3\": %lld}, "
          "\"counterexamples\": %lld, \"contain_K7\": %lld, "
          "\"counterexamples_containing_K7\": %lld, "
          "\"K7_free_by_min_M\": {\"0\": %lld, \"1\": %lld, \"2\": %lld, \"3\": %lld}, "
          "\"by_n\": {",
          label, emode == 2 ? "contract" : emode ? "edge" : "vertex", graphs, bymin[0], bymin[1], bymin[2], bymin[3],
          cex, k7, k7cex, bymin_k7free[0], bymin_k7free[1], bymin_k7free[2], bymin_k7free[3]);
  int first = 1;
  for (i = 0; i <= MAXN; ++i)
    if (byn[i][0])
      {
        fprintf(sf, "%s\"%d\": {\"graphs\": %lld, \"0\": %lld, \"1\": %lld, \"2\": %lld, \"3\": %lld, \"cex\": %lld}",
                first ? "" : ", ", i, byn[i][0], byn[i][1], byn[i][2], byn[i][3], byn[i][4], byn[i][5]);
        first = 0;
      }
  fprintf(sf, "}, \"cpu_seconds\": %.2f}\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
  if (sumfile) fclose(sf);
  return 0;
}
