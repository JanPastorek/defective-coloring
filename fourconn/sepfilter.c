/* sepfilter.c -- count / filter toroidal triangulations (surftri alpha lines
   on stdin) by separating triangles and vertex connectivity.

   For each graph: mindeg, has a separating triangle (3-cycle {a,b,c} with
   G - {a,b,c} disconnected), and is 4-connected (no vertex cut of size <= 3,
   tested by BFS on G - S for every |S| <= 3; only done when there is no
   separating triangle).  Independent of surftri's plugin_4conn.c.

   Usage: sepfilter [-o] [-s summary.json] [-l label]
     -o  echo graphs without a separating triangle to stdout             */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t set;
#define BIT(i) (((set)1) << (i))
static int n; static set adj[64];

static int connected(set alive)
{
  if (!alive) return 1;
  set seen = BIT(__builtin_ctzll(alive)), fr = seen;
  while (fr) {
    set nx = 0, f = fr;
    while (f) { int v = __builtin_ctzll(f); f &= f - 1; nx |= adj[v]; }
    nx &= alive & ~seen; seen |= nx; fr = nx;
  }
  return seen == alive;
}

int main(int argc, char **argv)
{
  int echo = 0; const char *sum = NULL, *label = "";
  for (int i = 1; i < argc; ++i) {
    if (!strcmp(argv[i], "-o")) echo = 1;
    else if (!strcmp(argv[i], "-s") && i + 1 < argc) sum = argv[++i];
    else if (!strcmp(argv[i], "-l") && i + 1 < argc) label = argv[++i];
    else { fprintf(stderr, "usage: sepfilter [-o] [-s summary] [-l label]\n"); return 2; }
  }
  static char line[8192];
  long long graphs = 0, mindeg_lt4 = 0, nosep = 0, fourconn = 0, nosep_not4c = 0, bad = 0;
  while (fgets(line, sizeof line, stdin)) {
    if (line[0] < '0' || line[0] > '9') continue;
    char *p = line; n = (int)strtol(p, &p, 10); while (*p == ' ') ++p;
    for (int i = 0; i < n; ++i) adj[i] = 0;
    int i = 0;
    for (; *p && *p != '\n'; ++p) { if (*p == ',') { ++i; continue; } int j = *p - 'a'; adj[i] |= BIT(j); adj[j] |= BIT(i); }
    ++graphs;
    set all = (n == 64) ? ~(set)0 : BIT(n) - 1;
    int md = 99, ne = 0;
    for (i = 0; i < n; ++i) { int d = __builtin_popcountll(adj[i]); ne += d; if (d < md) md = d; }
    if (ne != 6 * n) ++bad;               /* E = 3V on the torus */
    if (md < 4) ++mindeg_lt4;
    int sep = 0;
    for (int a = 0; a < n && !sep; ++a) {
      set nb = adj[a] & ~(BIT(a + 1) - 1);
      while (nb && !sep) { int b = __builtin_ctzll(nb); nb &= nb - 1;
        set cs = adj[a] & adj[b] & ~(BIT(b + 1) - 1);
        while (cs) { int c = __builtin_ctzll(cs); cs &= cs - 1;
          if (!connected(all & ~(BIT(a) | BIT(b) | BIT(c)))) { sep = 1; break; } } }
    }
    if (sep) continue;
    ++nosep;
    if (echo) fputs(line, stdout);
    int cut = 0;
    for (int a = 0; a < n && !cut; ++a) {
      if (!connected(all & ~BIT(a))) { cut = 1; break; }
      for (int b = a + 1; b < n && !cut; ++b) {
        if (!connected(all & ~(BIT(a) | BIT(b)))) { cut = 1; break; }
        for (int c = b + 1; c < n; ++c)
          if (!connected(all & ~(BIT(a) | BIT(b) | BIT(c)))) { cut = 1; break; }
      }
    }
    if (cut) ++nosep_not4c; else ++fourconn;
  }
  FILE *f = sum ? fopen(sum, "w") : stderr;
  fprintf(f, "{\"label\": \"%s\", \"graphs\": %lld, \"mindeg_lt4\": %lld, \"no_separating_triangle\": %lld, "
          "\"fourconnected\": %lld, \"no_sep_triangle_but_3cut\": %lld, \"bad_edge_count\": %lld}\n",
          label, graphs, mindeg_lt4, nosep, fourconn, nosep_not4c, bad);
  if (sum) fclose(f);
  return 0;
}
