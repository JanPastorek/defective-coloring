/* plugin_4conn.c -- surftri plugin: output only triangulations with no
   separating triangle (for the torus: exactly the 4-connected ones; this is
   re-checked independently by fourconn/validate_counts.py).

   Build:  make surftri_4c     (see makefile)
   Usage:  ./surftri_4c [usual surftri switches] n g

   A "separating triangle" here is a 3-cycle {x,y,z} such that G-{x,y,z}
   is disconnected.  Pruning rule (see fourconn/README.md for the proof):
   every child is obtained by splitting one vertex, and a split destroys only
   separating triangles that contain the split vertex.  Hence if a graph with
   nv vertices has r+1 pairwise vertex-disjoint separating triangles, where
   r = maxnv - nv, then every descendant at maxnv vertices has a separating
   triangle, and the whole subtree can be pruned.  r = 0 is the output filter.

   The test is applied to every child right after the extension and before
   the (expensive) canonicity test, via the PRE_CANON_OK hook added to
   scansimple(), and to the roots via PRE_FILTER_SIMPLE.  Both are
   deterministic functions of the graph, so res/mod splitting stays a
   partition of the output. */

#include <stdint.h>

typedef uint64_t fc_set;   /* MAXN <= 64 */
#define FC_BIT(i) (((fc_set)1) << (i))

static fc_set fc_nbr[MAXN];
static long long fc_pruned[MAXN+1];   /* subtrees pruned by level */
static int fc_disable = 0;            /* -Z: no pruning, output filter only */
static long long fc_other_cuts = 0;   /* outputs rejected only by the full
                                         cut test (expected to stay 0) */

/* Full check that G has no vertex cut of size <= 3 (G - S connected for all
   |S| <= 3, nv >= 5).  Run on every graph that passed the separating-
   triangle test, so the output is exactly the 4-connected triangulations
   independently of the fact that on the torus every 3-cut is a triangle. */
static int fc_connected_without(fc_set rm);
static int
fc_no_small_cut(void)
{
  int a, b, c;
  for (a = 0; a < nv; ++a)
    {
      if (!fc_connected_without(FC_BIT(a))) return 0;
      for (b = a + 1; b < nv; ++b)
        {
          if (!fc_connected_without(FC_BIT(a) | FC_BIT(b))) return 0;
          for (c = b + 1; c < nv; ++c)
            if (!fc_connected_without(FC_BIT(a) | FC_BIT(b) | FC_BIT(c)))
              return 0;
        }
    }
  return 1;
}

static void
fc_build(void)
{
  int i;
  EDGE *e, *ex;
  for (i = 0; i < nv; ++i)
    {
      fc_nbr[i] = 0;
      e = ex = firstedge[i];
      do { fc_nbr[i] |= FC_BIT(e->end); e = e->next; } while (e != ex);
    }
}

/* Is G - rm connected (rm a vertex set, G - rm nonempty)? */
static int
fc_connected_without(fc_set rm)
{
  fc_set all = (nv == 64 ? ~(fc_set)0 : FC_BIT(nv) - 1) & ~rm;
  fc_set seen, frontier, nxt;
  int v;
  if (all == 0) return 1;
  seen = frontier = all & (~all + 1);       /* lowest vertex */
  while (frontier)
    {
      nxt = 0;
      while (frontier)
        {
          v = __builtin_ctzll(frontier);
          frontier &= frontier - 1;
          nxt |= fc_nbr[v];
        }
      nxt &= all & ~seen;
      seen |= nxt;
      frontier = nxt;
    }
  return seen == all;
}

/* Collect separating triangles as vertex sets; stop after maxt found.
   Only non-facial 3-cycles are tested: a facial triangle never separates a
   triangulation of a closed surface (the links of its three vertices minus
   the face are paths that pairwise share the apex of the adjacent face, so
   all of N(x)+N(y)+N(z) lies in one component; a second component would
   then be disconnected from x,y,z and hence from the whole graph). */
static int
fc_sep_triangles(fc_set tri[], int maxt)
{
  int u, v, w, k = 0;
  fc_set t;
  EDGE *e, *ex;
  for (u = 0; u < nv; ++u)
    {
      e = ex = firstedge[u];
      do
        {
          v = e->end;
          if (v > u)
            {
              t = fc_nbr[u] & fc_nbr[v] & ~(FC_BIT(v + 1) - 1);   /* w > v */
              t &= ~(FC_BIT(e->next->end) | FC_BIT(e->prev->end)); /* faces */
              while (t)
                {
                  w = __builtin_ctzll(t); t &= t - 1;
                  if (!fc_connected_without(FC_BIT(u)|FC_BIT(v)|FC_BIT(w)))
                    {
                      tri[k++] = FC_BIT(u) | FC_BIT(v) | FC_BIT(w);
                      if (k >= maxt) return k;
                    }
                }
            }
          e = e->next;
        } while (e != ex);
    }
  return k;
}

/* Can at most `budget` vertices hit every set in tri[0..k-1]?
   If so, and want != NULL, OR into *want every vertex that occurs in some
   hitting set of size <= budget. */
static int
fc_hit(fc_set tri[], int k, fc_set chosen, int budget, fc_set *want)
{
  int i, found = 0;
  fc_set t;
  for (i = 0; i < k; ++i) if (!(tri[i] & chosen)) break;
  if (i == k) { if (want) *want |= chosen; return 1; }
  if (budget == 0) return 0;
  t = tri[i];
  while (t)
    {
      fc_set b = t & (~t + 1);
      t &= t - 1;
      if (fc_hit(tri, k, chosen | b, budget - 1, want))
        {
          found = 1;
          if (!want) return 1;
        }
    }
  return found;
}

#define FC_MAXTRI 4096
#define FC_MAXR 6       /* exact hitting-set test only when r <= FC_MAXR */

/* fc_H[nv]: for the node at level nv being expanded, the vertices that can
   be the split vertex of a child that has a 4-connected descendant at
   level maxnv when r = 1 (all vertices if there is no separating triangle). */
static fc_set fc_H[MAXN+1];
static int fc_Hvalid[MAXN+1];  /* fc_H[nv] is exact (all separating
                                   triangles of the node were found) */

/* Called on every node that survived canon() (scansimple entry).
   1 = keep, 0 = prune the subtree. */
static int
fc_keep(void)
{
  static fc_set tri[FC_MAXTRI];
  int r = maxnv - nv, k, i;
  fc_set want;

  if (nv < 5 || nv == maxnv) return 1;   /* leaves are tested pre-canon */
  fc_H[nv] = ~(fc_set)0;
  fc_Hvalid[nv] = 0;
  if (fc_disable) return 1;

  fc_build();
  k = fc_sep_triangles(tri, FC_MAXTRI);
  if (k >= FC_MAXTRI) return 1;
  fc_Hvalid[nv] = 1;
  if (k == 0 || r > FC_MAXR) return 1;
  if (r == 1)
    {
      /* vertices lying on every separating triangle */
      want = ~(fc_set)0;
      for (i = 0; i < k; ++i) want &= tri[i];
      if (want == 0) { ++fc_pruned[nv]; return 0; }
      fc_H[nv] = want;
      return 1;
    }
  if (!fc_hit(tri, k, 0, r, NULL)) { ++fc_pruned[nv]; return 0; }
  return 1;
}

/* Separating triangles through vertex v (non-facial ones only). */
static int
fc_sep_through(int v)
{
  int a, b;
  fc_set t;
  EDGE *e, *ex;
  e = ex = firstedge[v];
  do
    {
      a = e->end;
      t = fc_nbr[v] & fc_nbr[a] & ~(FC_BIT(e->next->end)|FC_BIT(e->prev->end));
      t &= ~(FC_BIT(a + 1) - 1);                     /* b > a */
      while (t)
        {
          b = __builtin_ctzll(t); t &= t - 1;
          if (!fc_connected_without(FC_BIT(v)|FC_BIT(a)|FC_BIT(b)))
            return 1;
        }
      e = e->next;
    } while (e != ex);
  return 0;
}

/* Test for a child at level maxnv, before canon().  The child was made by
   extension `deg` at edge e (e->start = u) of the parent; the new vertex is
   x = nv-1.  Contracting xu gives back the parent, so the child is a split
   of u; for deg 4 it is also a split of w = list[0]->end (the deleted
   edge's other end).  If the child is a split of v then
     (a) a parent triangle avoiding v survives as a separating triangle, so
         v must lie on every separating triangle of the parent (v in fc_H);
     (b) a triangle of the child avoiding {v,x} is separating iff it is
         separating in the parent (splitting/contracting an edge outside the
         cut keeps both sides).
   So, given (a), the child has a separating triangle iff it has one
   through v or through x. */
static int
fc_leaf_ok(EDGE *e, int deg, EDGE *list[])
{
  static fc_set tri[1];
  int i, x = nv - 1, v;

  if (deg < 4 || degree[x] < 4) { ++fc_pruned[nv]; return 0; }
  for (i = 0; i < nv; ++i)
    if (degree[i] < 4) { ++fc_pruned[nv]; return 0; }
  fc_build();

  if (!fc_disable && fc_Hvalid[nv-1])
    {
      v = e->start;
      if (!(fc_H[nv-1] & FC_BIT(v)))
        {
          if (deg == 4 && (fc_H[nv-1] & FC_BIT(list[0]->end)))
            v = list[0]->end;
          else { ++fc_pruned[nv]; return 0; }
        }
      if (fc_sep_through(v) || fc_sep_through(x)) { ++fc_pruned[nv]; return 0; }
    }
  else if (fc_sep_triangles(tri, 1) != 0) { ++fc_pruned[nv]; return 0; }

  return 1;
}

/* Output filter (got_one, after canon): full <=3-cut test. */
static int
fc_output_ok(void)
{
  fc_build();
  if (fc_no_small_cut()) return 1;
  ++fc_other_cuts;
  return 0;
}

/* Extension filter at level maxnv-1, before the extension is made:
   same conditions as (a) in fc_leaf_ok, plus deg >= 4. */
static int
fc_ext_ok(EDGE *e, int deg)
{
  if (deg < 4) return 0;
  if (fc_disable || !fc_Hvalid[nv]) return 1;
  if (fc_H[nv] & FC_BIT(e->start)) return 1;
  if (deg == 4 && (fc_H[nv] & FC_BIT(e->next->end))) return 1;
  return 0;
}

#define PRE_EXTEND_OK (nv != maxnv - 1 || fc_ext_ok(ext[i],degext[i]))
#define PRE_FILTER_SIMPLE (fc_keep())
#define FILTER(nbtot,nbop,doflip,connec) (fc_output_ok())
#define PRE_CANON_OK (nv < maxnv || fc_leaf_ok(ext[i],degext[i],save_list))

#define PLUGIN_SWITCHES else if (arg[j] == 'Z') fc_disable = 1;

#define SUMMARY fc_summary
static void
fc_summary(void)
{
  int i;
  fprintf(stderr, "plugin_4conn: pruning %s; rejected nodes by level:",
          fc_disable ? "OFF (output filter only)" : "on");
  for (i = 0; i <= maxnv; ++i)
    if (fc_pruned[i]) fprintf(stderr, " n%d:%lld", i, fc_pruned[i]);
  fprintf(stderr, "\nplugin_4conn: outputs rejected by a <=3-cut that is not "
          "a separating triangle: %lld\n", fc_other_cuts);
}
