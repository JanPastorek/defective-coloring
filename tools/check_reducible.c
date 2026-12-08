/* check_reducible.c -- completeness check for split4.

   split4 generates the 4-connected torus triangulations from the 21
   irreducible ones by vertex splits, each step staying 4-connected.  That is
   complete only if every 4-connected triangulation T that is not irreducible
   has an edge uv such that T/uv is again a 4-connected (simple) triangulation.

   This program reads triangulations in alphabetic format (e.g. from
   `surftri_m4c -m4 -a n 1`) and, for each one, looks for such an edge:
     * uv must have exactly 2 common neighbours (so T/uv is a simple
       triangulation);
     * T/uv, built as a graph from scratch, must have no 3-cycle whose
       removal disconnects it (tested by BFS for every 3-cycle of T/uv).
   It does not reuse split4's local legality argument.

   Output (stderr): counts of graphs with a 4-connectivity-preserving
   contraction, irreducible graphs (no contractible edge at all), and
   "stuck" graphs (contractible edges exist, but each one destroys
   4-connectivity).  Stuck graphs are printed on stdout; split4 would miss
   them and everything generated only through them. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define MAXN 64
typedef uint64_t set;
#define BIT(i) (((set)1) << (i))

static int n;
static set adj[MAXN];

static int
connected_without(const set *g, int m, set rm)
{
  set all = ((m == 64) ? ~(set)0 : BIT(m) - 1) & ~rm, seen, fr, nx;
  if (!all) return 1;
  seen = fr = all & (~all + 1);
  while (fr)
    {
      nx = 0;
      while (fr) { int v = __builtin_ctzll(fr); fr &= fr - 1; nx |= g[v]; }
      nx &= all & ~seen; seen |= nx; fr = nx;
    }
  return seen == all;
}

/* graph has no separating 3-cycle (and no cut of size <= 2 via degree) */
static int
four_connected(const set *g, int m)
{
  int a, b, c;
  for (a = 0; a < m; ++a)
    {
      set r = g[a] & ~(BIT(a + 1) - 1);
      while (r)
        {
          b = __builtin_ctzll(r); r &= r - 1;
          set t = g[a] & g[b] & ~(BIT(b + 1) - 1);
          while (t)
            {
              c = __builtin_ctzll(t); t &= t - 1;
              if (!connected_without(g, m, BIT(a) | BIT(b) | BIT(c))) return 0;
            }
        }
    }
  return 1;
}

/* contract uv: v merges into u, then vertices above v shift down by one */
static set
renum(set x, int v)
{
  set lo = x & (BIT(v) - 1), hi = x & ~((BIT(v) << 1) - 1);
  return lo | (hi >> 1);
}

static void
contract(int u, int v, set *h)
{
  int i, k = 0;
  for (i = 0; i < n; ++i)
    {
      if (i == v) continue;
      set s = adj[i];
      if (i == u) s |= adj[v];
      if (s & BIT(v)) s = (s & ~BIT(v)) | BIT(u);
      s &= ~BIT(i);
      h[k++] = renum(s, v);
    }
}

int
main(void)
{
  static char line[8192];
  long long total = 0, ok = 0, irred = 0, stuck = 0;
  set h[MAXN];
  while (fgets(line, sizeof line, stdin))
    {
      char *p;
      int i = 0, u, v;
      if (line[0] < '0' || line[0] > '9') continue;
      n = (int)strtol(line, &p, 10);
      while (*p == ' ') ++p;
      for (u = 0; u < n; ++u) adj[u] = 0;
      for (; *p && *p != '\n'; ++p)
        {
          if (*p == ',') { ++i; continue; }
          int j = *p - 'a';
          adj[i] |= BIT(j); adj[j] |= BIT(i);
        }
      ++total;
      int contractible = 0, found = 0;
      for (u = 0; u < n && !found; ++u)
        {
          set r = adj[u] & ~(BIT(u + 1) - 1);
          while (r && !found)
            {
              v = __builtin_ctzll(r); r &= r - 1;
              if (__builtin_popcountll(adj[u] & adj[v]) != 2) continue;
              ++contractible;
              contract(u, v, h);
              if (four_connected(h, n - 1)) found = 1;
            }
        }
      if (found) ++ok;
      else if (!contractible) ++irred;
      else { ++stuck; fputs(line, stdout); }
    }
  fprintf(stderr, "graphs=%lld reducible_in_class=%lld irreducible=%lld stuck=%lld\n",
          total, ok, irred, stuck);
  return stuck ? 1 : 0;
}
