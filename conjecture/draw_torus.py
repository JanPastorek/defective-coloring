#!/usr/bin/env python3
"""Draw a torus triangulation (surftri alpha line) in a square fundamental domain.
Usage: draw_torus.py "<alpha line>" out.png
Periodic Tutte embedding: homology periods from a tree-cotree decomposition,
uniform weights, unimodular basis change minimising edge length; checks that
every face is positively oriented (a valid embedding)."""
import numpy as np, itertools, sys
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
line=sys.argv[1]; out=sys.argv[2]
head,body=line.split(None,1); n=int(head)
rot=[[ord(c)-97 for c in r] for r in body.split(',')]
L='abcdefgh'[:n] if n<=8 else [chr(97+i) for i in range(n)]
E=sorted({(min(u,w),max(u,w)) for u in range(n) for w in rot[u]})
eid={e:i for i,e in enumerate(E)}
faces=set()
for u in range(n):
    r=rot[u]
    for i in range(len(r)):
        faces.add(frozenset((u,r[i],r[(i+1)%len(r)])))
faces=[tuple(sorted(f)) for f in faces]
assert len(faces)==2*n, len(faces)
# spanning tree
from collections import deque
par={0:None}; tree=set(); q=deque([0])
while q:
    u=q.popleft()
    for w in rot[u]:
        if w not in par: par[w]=u; tree.add(eid[(min(u,w),max(u,w))]); q.append(w)
# dual tree on non-tree edges
fe={}
for fi,f in enumerate(faces):
    for a,b in itertools.combinations(f,2): fe.setdefault(eid[(a,b)],[]).append(fi)
dpar={0:None}; dtree={}; q=deque([0]); 
adjF={}
for e,fs in fe.items():
    if e in tree: continue
    a,b=fs; adjF.setdefault(a,[]).append((b,e)); adjF.setdefault(b,[]).append((a,e))
order=[]
while q:
    f=q.popleft(); order.append(f)
    for g,e in adjF.get(f,[]):
        if g not in dpar: dpar[g]=(f,e); q.append(g)
assert len(dpar)==len(faces)
dtree_edges={e for (f,e) in [v for v in dpar.values() if v]}
left=[i for i in range(len(E)) if i not in tree and i not in dtree_edges]
assert len(left)==2, left
P={i:np.zeros(2) for i in tree}
P[left[0]]=np.array([1.,0.]); P[left[1]]=np.array([0.,1.])
def per(u,w):
    e=eid[(min(u,w),max(u,w))]
    return P[e] if u<w else -P[e]
# peel dual tree leaves (reverse BFS order)
for f in reversed(order):
    if dpar[f] is None: continue
    a,b,c=faces[f]; cyc=[(a,b),(b,c),(c,a)]
    unk=dpar[f][1]; s=np.zeros(2); sign=None
    for (x,y) in cyc:
        e=eid[(min(x,y),max(x,y))]
        if e==unk: sign=(1 if x<y else -1); continue
        s+=per(x,y)
    P[unk]= -s*sign
for f in faces:
    a,b,c=f; assert np.allclose(per(a,b)+per(b,c)+per(c,a),0)
# periodic Tutte
A=np.zeros((n,n)); B=np.zeros((n,2))
for v in range(n):
    for w in rot[v]:
        A[v,v]+=1; A[v,w]-=1; B[v]+=per(v,w)
A[0]=0; A[0,0]=1; B[0]=0
X=np.linalg.solve(A,B)

Y=X.copy()
def vec(u,w,M): return (Y[w]+per(u,w)-Y[u])@M.T
# search unimodular M minimizing total squared edge length
best=None
rng=range(-2,3)
for a,b,c,d in itertools.product(rng,repeat=4):
    if a*d-b*c not in (1,-1): continue
    M=np.array([[a,b],[c,d]],float)
    s=sum(np.sum(vec(u,w,M)**2) for u,w in E)
    if best is None or s<best[0]: best=(s,M)
M=best[1]
Z=(Y@M.T)
bo=None
for ox in np.linspace(0,1,41):
  for oy in np.linspace(0,1,41):
    W=(Z+np.array([ox,oy]))%1.0
    d=np.min(np.minimum(W,1-W))
    if bo is None or d>bo[0]: bo=(d,np.array([ox,oy]))
Z=Z+bo[1]
def lift(u,w): return Z[w]+per(u,w)@M.T
# orientation check
sg=[]
for u in range(n):
  r=rot[u]
  for i in range(len(r)):
    a,b,c=u,r[i],r[(i+1)%len(r)]; pb=lift(a,b); pc=lift(a,c); pa=Z[a]
    sg.append(np.sign((pb-pa)[0]*(pc-pa)[1]-(pb-pa)[1]*(pc-pa)[0]))
print('orientation signs', set(sg), 'M', M.tolist())
import networkx as nx
G=nx.Graph(E); K6=sorted(max(nx.find_cliques(G),key=len))
fig,ax=plt.subplots(figsize=(8,8))
sq=Polygon([[0,0],[1,0],[1,1],[0,1]],closed=True,fill=False,lw=2,ec='k')
ax.add_patch(sq)
clip=Polygon([[0,0],[1,0],[1,1],[0,1]],closed=True,transform=ax.transData)
for dx in range(-2,3):
  for dy in range(-2,3):
    sh=np.array([dx,dy],float)
    for f in faces:
        a,b,c=f
        pa=Z[a]+sh; pb=lift(a,b)+sh; pc=lift(a,c)+sh
        inK6=all(v in K6 for v in f)
        t=Polygon([pa,pb,pc],closed=True,fc='#fde2c4' if inK6 else '#eef3fa',ec='#555',lw=1.0)
        t.set_clip_path(clip); ax.add_patch(t)
Zm=Z%1.0
for v in range(n):
    p=Zm[v]
    c='#d62728' if v==7 else ('#1f77b4')
    ax.plot(*p,'o',ms=22,color='white',mec=c,mew=2.5,zorder=5)
    ax.text(*p,L[v],ha='center',va='center',fontsize=15,zorder=6,color=c,weight='bold')
ax.set_xlim(-0.05,1.05); ax.set_ylim(-0.05,1.05); ax.set_aspect('equal'); ax.axis('off')
ax.annotate('',xy=(0.55,-0.03),xytext=(0.45,-0.03),arrowprops=dict(arrowstyle='->',lw=2))
ax.annotate('',xy=(0.55,1.03),xytext=(0.45,1.03),arrowprops=dict(arrowstyle='->',lw=2))
ax.annotate('',xy=(-0.03,0.55),xytext=(-0.03,0.45),arrowprops=dict(arrowstyle='-|>',lw=2))
ax.annotate('',xy=(1.03,0.55),xytext=(1.03,0.45),arrowprops=dict(arrowstyle='-|>',lw=2))
ax.set_title("4-connected toroidal triangulation, n = 8 (opposite sides of the square identified)\n"
             "Non-edges: ah, ch, eh, bd.  Shaded: faces of the $K_6$ on {"+",".join(L[v] for v in K6)+"}",fontsize=11)
plt.savefig(out,dpi=200,bbox_inches='tight')
print(K6)
