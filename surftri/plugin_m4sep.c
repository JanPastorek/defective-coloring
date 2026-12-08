/* plugin_m4sep.c -- output filter for `surftri -m4`: keep only
   triangulations without a separating triangle, i.e. the 4-connected ones.

   Build:  make surftri_m4c        Run:  ./surftri_m4c -m4 [switches] n 1

   surftri -m4 generates the triangulations of minimum degree >= 4 directly
   (validated against a min-degree filter of the full output for n <= 12).
   This plugin only adds an output filter (FILTER hook in got_one): every
   non-facial 3-cycle {u,v,w} is tested with a BFS on G - {u,v,w}.  Facial
   triangles never separate (see ../fourconn/README.md, Lemma 1), and on a
   triangulation of a closed surface every vertex cut of size <= 3 spans a
   cycle, so "no separating triangle" is the same as 4-connected.  This is
   also checked independently by ../fourconn/validate_counts.py. */

#include <stdint.h>
typedef uint64_t m4_set;
#define M4_BIT(i) (((m4_set)1) << (i))
static m4_set m4_nbr[MAXN];
static long long m4_rejected = 0;

static int
m4_connected_without(m4_set rm)
{
  m4_set all = (M4_BIT(nv) - 1) & ~rm, seen, frontier, nxt;
  int v;
  seen = frontier = all & (~all + 1);
  while (frontier)
    {
      nxt = 0;
      while (frontier) { v = __builtin_ctzll(frontier); frontier &= frontier - 1; nxt |= m4_nbr[v]; }
      nxt &= all & ~seen; seen |= nxt; frontier = nxt;
    }
  return seen == all;
}

static int
m4_no_sep_triangle(void)
{
  int u, v, w;
  m4_set t;
  EDGE *e, *ex;
  for (u = 0; u < nv; ++u)
    {
      m4_nbr[u] = 0;
      e = ex = firstedge[u];
      do { m4_nbr[u] |= M4_BIT(e->end); e = e->next; } while (e != ex);
    }
  for (u = 0; u < nv; ++u)
    {
      e = ex = firstedge[u];
      do
        {
          v = e->end;
          if (v > u)
            {
              t = m4_nbr[u] & m4_nbr[v] & ~(M4_BIT(v + 1) - 1);
              t &= ~(M4_BIT(e->next->end) | M4_BIT(e->prev->end));
              while (t)
                {
                  w = __builtin_ctzll(t); t &= t - 1;
                  if (!m4_connected_without(M4_BIT(u) | M4_BIT(v) | M4_BIT(w)))
                    { ++m4_rejected; return 0; }
                }
            }
          e = e->next;
        } while (e != ex);
    }
  return 1;
}

#define FILTER(nbtot,nbop,doflip,connec) (m4_no_sep_triangle())
#define SUMMARY m4_summary
static void m4_summary(void)
{
  if (minimumdeg != 4)
    fprintf(stderr, "plugin_m4sep: WARNING: run with -m4 (output is not min-degree-4 otherwise)\n");
  fprintf(stderr, "plugin_m4sep: rejected %lld min-degree-4 triangulations with a separating triangle\n",
          m4_rejected);
}
