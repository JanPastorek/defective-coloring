/* split4 -- toroidal triangulations without separating triangles
   (= 4-connected), by canonical construction path over nontrivial vertex
   splits from the 21 irreducible torus triangulations.  Author: J. Pastorek.

   Usage: split4 N [count|code|alpha] [res/mod]
     count (or no mode) : count only (on stderr)
     code    : headerless binary planar-code-like stream (see README)
     alpha   : surftri/plantri alphabetic lines, e.g. for conjecture/imcheck
   The irreducible bases are read from $SPLIT4_ALPHA, else
   tmp/surftri/genus1.alpha, else surftri/genus1.alpha (relative to cwd).
   Equivalence includes reflection of the map. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif
#define N 20
#define K (7*N)
#define BIT(v) (1u<<(v))
typedef unsigned char Byte;
typedef struct { int n,d[N]; Byte r[N][N]; unsigned adj[N]; } Map;
static int target,stream;
static int part,parts=1,branch;
static unsigned long long total;

static void add(Map *g,int v,int w){
    g->r[v][g->d[v]++]=w;
    g->adj[v]|=BIT(w);
}
static void split(Map *g,Map *h,int v,int i,int j){
    int z=g->n,a=g->r[v][i],b=g->r[v][j],u,k,w;
    unsigned moved=0;
    memset(h,0,sizeof *h);
    h->n=z+1;
    for(k=i;k<=j;k++){
        w=g->r[v][k];
        add(h,z,w);
        if(k>i && k<j)moved|=BIT(w);
    }
    add(h,z,v);
    for(u=0;u<z;u++)for(k=0;k<g->d[u];k++){
        w=g->r[u][k];
        if(u==v){
            if(k<=i || k>=j)add(h,v,w);
            if(k==i)add(h,v,z);
        }else if(w!=v)add(h,u,w);
        else{
            if(u==a)add(h,u,z);
            add(h,u,(moved&BIT(u))?z:v);
            if(u==b)add(h,u,z);
        }
    }
}
static int connected(Map *g,unsigned removed){
    unsigned left=(BIT(g->n)-1)&~removed,front=left&-left;
    int i;
    while(front){
        left&=~front;
        unsigned next=0;
        for(i=0;front;i++,front>>=1)if(front&1)next|=g->adj[i];
        front=next&left;
    }
    return !left;
}
/* Only triangles through the contracted vertex can become separators.
   A triangle inherited from one endpoint stays facial or essential.
   New triangles correspond to edges between exclusive neighbours. */
static int legal(Map *g,int u,int v){
    unsigned x=g->adj[u],y=g->adj[v],c=x&y;
    int i,j;
    if(!c || !(c&(c-1)))return 0;
    c&=c-1;
    if(c&(c-1))return 0;
    unsigned a=x&~y&~BIT(v),b=y&~x&~BIT(u);
    for(i=0;i<g->n;i++)if(a&BIT(i)){
        unsigned cross=g->adj[i]&b;
        for(j=0;cross;j++,cross>>=1)
            if((cross&1)&&!connected(g,BIT(u)|BIT(v)|BIT(i)|BIT(j)))return 0;
    }
    return 1;
}
/* Rooted rotation code: breadth-first numbering, each rotation starts
   at the discovery edge. Both global orientations are considered. */
static void rooted(Map *g,int u,int v,int dir,Byte *out){
    int id[N]={0},queue[N],parent[N],size=1,i,j,k,w,d;
    queue[0]=u;parent[u]=v;id[u]=1;
    for(i=0;i<size;i++){
        u=queue[i];d=g->d[u];
        for(j=0;g->r[u][j]!=parent[u];j++){}
        *out++=d;
        for(k=0;k<d;k++){
            w=g->r[u][j];
            if(!id[w]){parent[w]=u;queue[size++]=w;id[w]=size;}
            *out++=id[w];
            j=(j+dir+d)%d;
        }
    }
}
static int rank_edge(Map *g,int u,int v){
    int a=g->d[u],b=g->d[v];
    return a<b?a*N+b:b*N+a;
}
static void key(Map *g,int u,int v,Byte *best){
    Byte buf[K];
    int flip,dir,len=7*g->n;
    memset(best,255,len);
    for(flip=0;flip<2;flip++)for(dir=-1;dir<=1;dir+=2){
        rooted(g,flip?v:u,flip?u:v,dir,buf);
        if(memcmp(buf,best,len)<0)memcpy(best,buf,len);
    }
}
static int canonical(Map *g,int p,Byte *result){
    int z=g->n-1,rank=rank_edge(g,p,z),u,v,k,r;
    Byte other[K];
    int ties[3*N][2],nt=0;
    for(u=0;u<z;u++)for(k=0;k<g->d[u];k++){
        v=g->r[u][k];
        if(v<=u || (u==p && v==z))continue;
        r=rank_edge(g,u,v);
        if(r>rank || !legal(g,u,v))continue;
        if(r<rank)return 0;
        ties[nt][0]=u;
        ties[nt++][1]=v;
    }
    key(g,p,z,result);
    for(k=0;k<nt;k++){
        key(g,ties[k][0],ties[k][1],other);
        if(memcmp(other,result,7*g->n)<0)return 0;
    }
    return 1;
}
static void visit(Map *g){
    int v,i,j,k,count=0,len=7*(g->n+1);
    if(g->n==11 && branch++%parts!=part)return;
    if(g->n==target){
        total++;
        if(stream==2){
            printf("%d ",g->n);
            for(v=0;v<g->n;v++){
                for(i=0;i<g->d[v];i++)putchar('a'+g->r[v][i]);
                putchar(v+1<g->n?',':'\n');
            }
        }else if(stream){
            putchar(g->n);
            for(v=0;v<g->n;v++){
                for(i=0;i<g->d[v];i++)putchar(1+g->r[v][i]);
                putchar(0);
            }
        }
        return;
    }
    /* Sum of d(v)(d(v)-3)/2 is bounded by 3n(n-4). */
    Byte (*seen)[K]=malloc(3*N*N*K);
    if(!seen)exit(3);
    Map child;
    for(v=0;v<g->n;v++)for(i=0;i<g->d[v];i++)
        for(j=i+2;j<g->d[v];j++){
            if(!i && j==g->d[v]-1)continue;
            split(g,&child,v,i,j);
            if(!canonical(&child,v,seen[count]))continue;
            for(k=0;k<count;k++)if(!memcmp(seen[k],seen[count],len))break;
            if(k<count)continue;
            count++;
            visit(&child);
        }
    free(seen);
}
int main(int argc,char **argv){
    FILE *f;
    char line[512],*s;
    int bases=0,v;
    const char *alpha=getenv("SPLIT4_ALPHA");
    if(argc<2 || argc>4 || (target=atoi(argv[1]))<7 || target>N ||
       (argc>=3 && strcmp(argv[2],"code") && strcmp(argv[2],"alpha") && strcmp(argv[2],"count"))){
        fprintf(stderr,"usage: split4 N [count|code|alpha] [res/mod]   (7 <= N <= %d)\n",N);
        return 1;
    }
    if(argc==4 && (target<11 || sscanf(argv[3],"%d/%d",&part,&parts)!=2 ||
                   part<0 || part>=parts))return 1;
    stream=argc>=3 ? (strcmp(argv[2],"alpha")==0 ? 2 : strcmp(argv[2],"code")==0 ? 1 : 0) : 0;
#ifdef _WIN32
    if(stream==1)_setmode(_fileno(stdout),_O_BINARY);
#endif
    f=alpha?fopen(alpha,"r"):fopen("tmp/surftri/genus1.alpha","r");
    if(!f && !alpha)f=fopen("surftri/genus1.alpha","r");
    if(!f){fprintf(stderr,"split4: cannot open genus1.alpha\n");return 2;}
    while(fgets(line,sizeof line,f)){
        Map g={0};
        g.n=strtol(line,&s,10);
        if(g.n<7 || g.n>N)return 2;
        for(v=0;v<g.n;v++){
            while(*s==' ' || *s==',')s++;
            while(*s>='a' && *s<'a'+g.n)add(&g,v,*s++-'a');
            if(g.d[v]<4)return 2;
        }
        bases++;
        if(g.n<=target)visit(&g);
    }
    fclose(f);
    if(bases!=21 || fflush(stdout) || ferror(stdout))return 2;
    fprintf(stderr,"n=%d count=%llu\n",target,total);
    return 0;
}
