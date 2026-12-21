/*
 * lift_tabu.c - tabu search for (8,4)-graphs that are regular voltage lifts
 * of a small base multigraph, with voltages in a metacyclic group
 * Γ = Z_m x|_r Z_n.  The lift has k*|Γ| vertices, k = number of base vertices.
 *
 * Base graph spec: "k:s-t,s-t,..." (loops allowed: s-s).  Lift adjacency:
 *   edge e = (s,t) with voltage α:   (s,g) ~ (t, g·α)
 * Loops get non-identity, non-involution voltages, so each loop contributes 2
 * to the degree, just as in the base graph.
 * Γ acts on the left on every fibre, so a BFS from (v,1) for each base vertex
 * v gives the exact diameter.
 *
 * The objective is sum_v |B4(v,1)| * BIG + sum_v |B3(v,1)|.  Each step tries
 * replacing one voltage by every element of Γ.  The first non-loop edge of a
 * spanning tree may be fixed to the identity (-T flag) without loss of
 * generality.
 *
 * Usage: ./lift_tabu "spec" m n r seconds seed [tenure] [restart_after]
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static int m,n,r,G,*rpow,*mt,*invt;
static int K, E, es[64], et[64], fixed[64];
static int V, *queue; static unsigned char *dist;
/* adjacency in base: for vertex v, list of (edge, direction) */
static int nadj[16], adj_e[16][32], adj_dir[16][32];

static long bfs_from(int root, const int *volt, int *b3){
  memset(dist,255,V); int h=0,t=0,t3=0; int s=root*G; queue[t++]=s; dist[s]=0;
  while(h<t){ int x=queue[h++], d=dist[x]; if(d==4) continue; if(d==3 && !t3) t3=t;
    int bv=x/G, g=x%G; const int *row=mt+(long)g*G;
    for(int j=0;j<nadj[bv];j++){ int e=adj_e[bv][j]; int tv, gg;
      if(adj_dir[bv][j]==0){ tv=et[e]; gg=row[volt[e]]; }
      else { tv=es[e]; gg=row[invt[volt[e]]]; }
      int y=tv*G+gg; if(dist[y]==255){ dist[y]=d+1; queue[t++]=y; } } }
  *b3=t3; return t;
}
static long eval(const int *volt){
  long s4=0,s3=0; for(int v=0;v<K;v++){ int b3; s4+=bfs_from(v,volt,&b3); s3+=b3; }
  return s4*4096L*16 + s3;
}

int main(int argc,char**argv){
  if(argc<7){ fprintf(stderr,"usage: %s spec m n r seconds seed [tenure] [restart_after]\n",argv[0]); return 1; }
  char *spec=argv[1]; K=atoi(spec); char *p=strchr(spec,':')+1;
  E=0; while(*p){ int s=strtol(p,&p,10); p++; int t=strtol(p,&p,10); es[E]=s; et[E]=t; E++; if(*p==',') p++; }
  m=atoi(argv[2]); n=atoi(argv[3]); r=atoi(argv[4]); double secs=atof(argv[5]);
  rs=0x9E3779B97F4A7C15ULL^((uint64_t)atoll(argv[6])*0xBF58476D1CE4E5B9ULL);
  int tenure=argc>7?atoi(argv[7]):30, restart_after=argc>8?atoi(argv[8]):300;
  G=m*n; V=K*G; rpow=malloc(sizeof(int)*m); long pp=1%n;
  for(int u=0;u<m;u++){ rpow[u]=(int)pp; pp=pp*r%n; }
  if(pp!=1%n){ fprintf(stderr,"bad r\n"); return 1; }
  mt=malloc(sizeof(int)*(long)G*G); invt=malloc(sizeof(int)*G);
  for(int a=0;a<G;a++){ int x=a/n,y=a%n;
    for(int b=0;b<G;b++){ int u=b/n,v=b%n; mt[(long)a*G+b]=((x+u)%m)*n+(int)(((long)y*rpow[u]+v)%n); }
    int u=(m-x)%m; invt[a]=u*n+(int)((n-((long)y*rpow[u])%n)%n); }
  int deg[16]={0};
  for(int e=0;e<E;e++){ int s=es[e],t=et[e];
    adj_e[s][nadj[s]]=e; adj_dir[s][nadj[s]++]=0; deg[s]++;
    if(s!=t){ adj_e[t][nadj[t]]=e; adj_dir[t][nadj[t]++]=1; deg[t]++; }
    else { adj_e[s][nadj[s]]=e; adj_dir[s][nadj[s]++]=1; deg[s]++; } }
  for(int v=0;v<K;v++) if(deg[v]>8){ fprintf(stderr,"degree %d at %d\n",deg[v],v); return 1; }
  /* spanning tree: fix voltages to identity (union-find over non-loop edges) */
  int uf[16]; for(int v=0;v<K;v++) uf[v]=v;
  for(int e=0;e<E;e++){ if(es[e]==et[e]) continue; int a=es[e],b=et[e];
    while(uf[a]!=a) a=uf[a]; while(uf[b]!=b) b=uf[b]; if(a!=b){ uf[a]=b; fixed[e]=1; } }
  queue=malloc(sizeof(int)*V); dist=malloc(V);
  int *tabu=calloc((size_t)E*G,sizeof(int));
  clock_t t0=clock(); long gbest=0; int restarts=0; int volt[64];
  long TARGET4=(long)K*V;
  #define OK(e,x) (es[e]!=et[e] || ((x)!=0 && invt[x]!=(x)))
  while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
    restarts++;
    for(int e=0;e<E;e++){ if(fixed[e]) volt[e]=0; else do volt[e]=rnd()%G; while(!OK(e,volt[e])); }
    long cur=eval(volt), rbest=cur; int since=0; memset(tabu,0,sizeof(int)*(size_t)E*G);
    for(int step=1; since<restart_after && (double)(clock()-t0)/CLOCKS_PER_SEC<secs; step++){
      long bv=-1; int be=-1,bx=-1,nt=0;
      for(int e=0;e<E;e++){ if(fixed[e]) continue; int old=volt[e];
        for(int x=0;x<G;x++){ if(x==old || !OK(e,x)) continue;
          volt[e]=x; long v=eval(volt); volt[e]=old;
          if(tabu[(size_t)e*G+x]>step && v<=gbest) continue;
          if(v>bv){ bv=v; be=e; bx=x; nt=1; } else if(v==bv && rnd()%(++nt)==0){ be=e; bx=x; } } }
      if(be<0) break;
      tabu[(size_t)be*G+volt[be]]=step+tenure; volt[be]=bx; cur=bv;
      if(cur>rbest){ rbest=cur; since=0; } else since++;
      if(cur>gbest){ gbest=cur;
        fprintf(stderr,"[%.0fs r%d s%d] sumB4=%ld/%ld\n",(double)(clock()-t0)/CLOCKS_PER_SEC,restarts,step,gbest>>16,TARGET4); }
      if((cur>>16)==TARGET4){
        printf("HIT V=%d base=%s group=Z%d x|_%d Z%d voltages:",V,spec,m,r,n);
        for(int e=0;e<E;e++) printf(" (%d,%d)",volt[e]/n,volt[e]%n);
        printf("\n"); fflush(stdout); return 0; }
    }
  }
  fprintf(stderr,"done: best sumB4=%ld/%ld restarts=%d\n",gbest>>16,TARGET4,restarts);
  return 2;
}
