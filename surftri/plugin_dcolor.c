/*
 * plugin_dcolor.c: defective coloring while surftri generates.
 *
 * Build:  make surftri_dc
 * Use:    DCOLOR_DEFECTS="0,1,1,1 0,0,1,2 0,0,0,3" ./surftri_dc -a 12 1 [res/mod]
 *
 * surftri builds every triangulation from its parent in the generation tree
 * by one vertex splitting (extend3/extend4/extendn add the vertex numbered
 * nv and keep all other vertex numbers).  This plugin keeps, for every level
 * of the recursion, a (d_1,...,d_k)-coloring of the current graph.  A child
 * inherits the parent's colors on the old vertices, the new vertex takes the
 * color that creates the least overload, and tabu local search repairs any
 * conflict (it only touches overloaded vertices and their same-colored
 * neighbours, so it works near the split).  If the repair fails, the child is
 * colored from scratch by the greedy + local search + exact pipeline of
 * ../fastcolor/dc_search.h.
 *
 * Output: the -a graph lines are written exactly as by plain surftri.  Before
 * each graph line the plugin writes one comment line
 *
 *     #@ <tok_1>\t<tok_2>...        (one token per defect vector)
 *
 * with tokens as in fastcolor/dcfast.c:
 *     P<coloring>  inherited parent coloring was valid after coloring the new vertex
 *     R<coloring>  inherited coloring repaired by local search
 *     G/L<coloring> greedy / local search from scratch, E<coloring> exact search
 *     I  exact search proved there is no coloring, U  undecided
 * The coloring is given in the vertex labels of the graph line that follows
 * (vertex labelled 'a' first).  Lines starting with '#' are ignored by
 * census/run_census.py's hash and by census/verify_certificates.py, so the
 * merged stream can be fed to both.  Every coloring is checked against the
 * code that is about to be written before it is printed.
 */

#include "dc_search.h"   /* in ../fastcolor; the makefile passes -I */

#define DCP_MAXD 8
static int dcp_nd = 0;
static int dcp_D[DCP_MAXD][DC_MAXK], dcp_K[DCP_MAXD];
static int dcp_col[DCP_MAXD][MAXN + 1][DC_MAXN];   /* coloring per level */
static int dcp_have[DCP_MAXD][MAXN + 1];
static long long dcp_cnt[DCP_MAXD][8];               /* P R G L E I U | interior fails */
static int dcp_steps_factor = 50;

static void compute_code(unsigned char code[]);
static void compute_code_mirror(unsigned char code[]);

static void
dcp_init(void)
{
  const char *s = getenv("DCOLOR_DEFECTS");
  const char *t = getenv("DCOLOR_SEED");
  if (!s || !*s) s = "0,1,1,1 0,0,1,2 0,0,0,3";
  if (t) dc_rng ^= (unsigned long long)atoll(t) * 0x9E3779B97F4A7C15ULL;
  if (maxnv > DC_MAXN)
    {
      fprintf(stderr, ">E plugin_dcolor: at most %d vertices\n", DC_MAXN);
      exit(1);
    }
  while (*s)
    {
      while (*s == ' ' || *s == ';') ++s;
      if (!*s) break;
      if (dcp_nd >= DCP_MAXD) { fprintf(stderr, ">E plugin_dcolor: too many vectors\n"); exit(1); }
      int k = 0;
      char *p;
      while (*s && *s != ' ' && *s != ';')
	{
	  if (k >= DC_MAXK) { fprintf(stderr, ">E plugin_dcolor: too many colours\n"); exit(1); }
	  dcp_D[dcp_nd][k++] = (int)strtol(s, &p, 10);
	  if (p == s) { fprintf(stderr, ">E plugin_dcolor: bad DCOLOR_DEFECTS\n"); exit(1); }
	  s = p;
	  if (*s == ',') ++s;
	}
      dcp_K[dcp_nd++] = k;
    }
  dc_node_limit = 100000000L;
}

/* header line, written before the first graph (outfile is opened after init) */
static void
dcp_header(void)
{
  static int done = 0;
  if (done) return;
  done = 1;
  fprintf(outfile, "# dcolor defects");
  for (int q = 0; q < dcp_nd; ++q)
    {
      fputc(' ', outfile);
      for (int i = 0; i < dcp_K[q]; ++i) fprintf(outfile, "%s%d", i ? "," : "", dcp_D[q][i]);
    }
  fputc('\n', outfile);
}

/* copy the current surftri graph into dc_n / dc_deg / dc_adj (internal labels) */
static void
dcp_load(void)
{
  dc_n = nv;
  for (int v = 0; v < nv; ++v)
    {
      EDGE *e = firstedge[v], *r = e;
      int d = 0;
      do { dc_adj[v][d++] = r->end; r = r->next; } while (r != e);
      dc_deg[v] = d;
    }
}

static void
dcp_set_vector(int q)
{
  DC_K = dcp_K[q];
  memcpy(dc_dv, dcp_D[q], DC_K * sizeof(int));
}

/* color the current graph (loaded) for vector q into col; returns the tag */
static char
dcp_color(int q, int *col)
{
  int steps = dcp_steps_factor * dc_n;
  dcp_set_vector(q);
  if (nv > nvroot && dcp_have[q][nv - 1])
    {
      int v = nv - 1, best = 0, bc = 1 << 30;
      memcpy(col, dcp_col[q][nv - 1], (nv - 1) * sizeof(int));
      col[v] = -1;
      /* new vertex: least overload created */
      for (int b = 0; b < DC_K; ++b)
	{
	  int s = 0, c;
	  for (int j = 0; j < dc_deg[v]; ++j) s += col[dc_adj[v][j]] == b;
	  c = dc_ex(s, dc_dv[b]);
	  for (int j = 0; j < dc_deg[v]; ++j)
	    {
	      int u = dc_adj[v][j], su = 0;
	      if (col[u] != b) continue;
	      for (int t = 0; t < dc_deg[u]; ++t) su += col[dc_adj[u][t]] == b;
	      c += dc_ex(su + 1, dc_dv[b]) - dc_ex(su, dc_dv[b]);
	    }
	  if (c < bc) { bc = c; best = b; }
	}
      col[v] = best;
      int r = dc_local_search(col, 1, steps);
      if (r == 2) return 'P';
      if (r == 1) return 'R';
    }
  int r = dc_local_search(col, 0, steps);
  if (r == 2) return 'G';
  if (r == 1) return 'L';
  r = dc_exact(col);
  if (r == 1) return 'E';
  return r == 0 ? 'I' : 'U';
}

static int
dcp_tagidx(char t)
{
  switch (t) { case 'P': return 0; case 'R': return 1; case 'G': return 2; case 'L': return 3;
  case 'E': return 4; case 'I': return 5; default: return 6; }
}

/* interior node of the recursion: store a coloring for the children */
static int
dcp_node(void)
{
  if (nv >= maxnv) return 1;          /* leaves are handled in dcp_leaf() */
  dcp_load();
  for (int q = 0; q < dcp_nd; ++q)
    {
      char t = dcp_color(q, dcp_col[q][nv]);
      dcp_have[q][nv] = (t != 'I' && t != 'U');
      if (!dcp_have[q][nv]) dcp_cnt[q][7]++;
    }
  return 1;
}

/* BFS numbering used by compute_code (dir 0) / compute_code_mirror (dir 1) */
static void
dcp_numbering(int number[], int mirror)
{
  EDGE *startedge[MAXN + 1], *temp, *run, *given;
  int last, actual;
  for (int i = 0; i < nv; ++i) number[i] = 0;
  given = code_edge == NULL ? firstedge[0] : code_edge;
  number[given->start] = 1;
  number[given->end] = 2;
  last = 2;
  startedge[1] = given->invers;
  actual = 1;
  temp = given;
  while (last < nv)
    {
      for (run = mirror ? temp->prev : temp->next; run != temp; run = mirror ? run->prev : run->next)
	if (!number[run->end])
	  {
	    startedge[last] = run->invers;
	    number[run->end] = ++last;
	  }
      temp = startedge[actual++];
    }
}

/* leaf (output graph): color, translate to the output labels, check, print */
static int
dcp_leaf(int nbop, int doflip)
{
  static int col[DC_MAXN], number[MAXN + 1], lab[DC_MAXN];
  static unsigned char code[MAXN + MAXE + 4];
  static int cadj[DC_MAXN][DC_MAXN], cdeg[DC_MAXN];
  int mirror = (nbop == 0);
  dcp_header();
  if (doflip)
    {
      fprintf(stderr, ">E plugin_dcolor: -o (two lines per graph) is not supported\n");
      exit(1);
    }
  dcp_load();
  dcp_numbering(number, mirror);
  /* decode the code that write_alpha() is about to print */
  if (mirror) compute_code_mirror(code); else compute_code(code);
  {
    int v = 0, p = 1;
    for (v = 0; v < nv; ++v)
      {
	cdeg[v] = 0;
	while (code[p]) cadj[v][cdeg[v]++] = code[p++] - 1;
	++p;
      }
  }
  /* check the numbering: internal edge v-u must be code edge number[v]-number[u] */
  for (int v = 0; v < nv; ++v)
    {
      int a = number[v] - 1;
      if (a < 0 || cdeg[a] != dc_deg[v]) { fprintf(stderr, ">E plugin_dcolor: numbering mismatch\n"); exit(1); }
      for (int j = 0; j < dc_deg[v]; ++j)
	{
	  int b = number[dc_adj[v][j]] - 1, ok = 0;
	  for (int t = 0; t < cdeg[a]; ++t) if (cadj[a][t] == b) { ok = 1; break; }
	  if (!ok) { fprintf(stderr, ">E plugin_dcolor: numbering mismatch\n"); exit(1); }
	}
    }
  fputs("#@ ", outfile);
  for (int q = 0; q < dcp_nd; ++q)
    {
      char t = dcp_color(q, col);
      dcp_cnt[q][dcp_tagidx(t)]++;
      if (q) fputc('\t', outfile);
      fputc(t, outfile);
      if (t == 'I' || t == 'U') continue;
      for (int v = 0; v < nv; ++v) lab[number[v] - 1] = col[v];
      /* check against the code graph */
      for (int a = 0; a < nv; ++a)
	{
	  int s = 0;
	  for (int j = 0; j < cdeg[a]; ++j) s += lab[cadj[a][j]] == lab[a];
	  if (lab[a] < 0 || lab[a] >= dcp_K[q] || s > dcp_D[q][lab[a]])
	    { fprintf(stderr, ">E plugin_dcolor: invalid coloring\n"); exit(1); }
	}
      for (int a = 0; a < nv; ++a) fputc('0' + lab[a], outfile);
    }
  fputc('\n', outfile);
  return 1;
}

static void
dcp_summary(void)
{
  fprintf(stderr, "{\"plugin_dcolor\": [");
  for (int q = 0; q < dcp_nd; ++q)
    {
      fprintf(stderr, "%s{\"defects\": \"", q ? ", " : "");
      for (int i = 0; i < dcp_K[q]; ++i) fprintf(stderr, "%s%d", i ? "," : "", dcp_D[q][i]);
      fprintf(stderr, "\", \"P\": %lld, \"R\": %lld, \"G\": %lld, \"L\": %lld, \"E\": %lld, \"I\": %lld, \"U\": %lld, \"interior_fail\": %lld}",
	      dcp_cnt[q][0], dcp_cnt[q][1], dcp_cnt[q][2], dcp_cnt[q][3], dcp_cnt[q][4],
	      dcp_cnt[q][5], dcp_cnt[q][6], dcp_cnt[q][7]);
    }
  fprintf(stderr, "], \"ls_steps\": %ld}\n", dc_ls_steps_total);
}

#define PLUGIN_INIT dcp_init()
#define PRE_FILTER_SIMPLE (dcp_node())
#define FILTER(nbtot,nbop,doflip,connec) (dcp_leaf(nbop,doflip))
#define SUMMARY dcp_summary
