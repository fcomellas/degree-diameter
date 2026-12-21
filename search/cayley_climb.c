/*
 * cayley_climb.c - hill-climbing search for degree-8, diameter-4 Cayley graphs
 * on a metacyclic group Z_m x|_r Z_n.  The objective is the number of vertices
 * within distance 4 of the identity; a hit means that count equals N = m*n.
 *
 * A move replaces one generator "slot" (an involution or an {a, a^-1} pair)
 * by a random new one; moves that do not decrease the objective are kept.
 * Restarts after `stall` non-improving moves.
 *
 * Usage: ./cayley_climb m n r seconds seed [stall] [temperature]
 * With temperature T>0, worse moves are accepted with probability exp(-delta/T).
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <math.h>

static uint64_t rs;
static inline uint64_t rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static int m,n,r,N,*rpow,*queue; static unsigned char *dist;

static inline int prod(int a,int b){int x=a/n,y=a%n,u=b/n,v=b%n;
  return ((x+u)%m)*n+(int)(((long)y*rpow[u]+v)%n);}
static int inv(int a){int x=a/n,y=a%n,u=(m-x)%m;
  return u*n+(int)((n-((long)y*rpow[u])%n)%n);}

/* slots: each slot is either an involution (1 edge) or a pair (2 edges). */
typedef struct { int a, ai; } slot;
static int expand(slot *s,int ns,int *g){int k=0;for(int i=0;i<ns;i++){g[k++]=s[i].a; if(s[i].ai!=s[i].a) g[k++]=s[i].ai;} return k;}

static int ball4(int *g,int k){
  memset(dist,255,N); int h=0,t=0; queue[t++]=0; dist[0]=0;
  while(h<t){int a=queue[h++],d=dist[a]; if(d==4) continue;
    for(int j=0;j<k;j++){int b=prod(a,g[j]); if(dist[b]==255){dist[b]=d+1;queue[t++]=b;}}}
  return t;
}

static slot randslot(int room){ /* room = edges still free */
  for(;;){ int a=1+rnd()%(N-1), ai=inv(a);
    if(ai==a || room>=2) return (slot){a,ai}; }
}

int main(int argc,char**argv){
  if(argc<6){fprintf(stderr,"usage: %s m n r seconds seed [stall]\n",argv[0]);return 1;}
  m=atoi(argv[1]);n=atoi(argv[2]);r=atoi(argv[3]);double secs=atof(argv[4]);
  rs=0x9E3779B97F4A7C15ULL^((uint64_t)atoll(argv[5])*0xBF58476D1CE4E5B9ULL);
  int stall= argc>6?atoi(argv[6]):3000; double T= argc>7?atof(argv[7]):0.0;
  N=m*n; rpow=malloc(sizeof(int)*m); queue=malloc(sizeof(int)*N); dist=malloc(N);
  long p=1%n; for(int u=0;u<m;u++){rpow[u]=(int)p; p=p*r%n;}
  if(p!=1%n){fprintf(stderr,"bad r: r^m != 1 mod n\n");return 1;}
  clock_t t0=clock(); int best=0; long restarts=0;
  slot s[8],t[8]; int g[8];
  while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
    restarts++;
    int ns=0,deg=0; while(deg<8){ slot x=randslot(8-deg); s[ns++]=x; deg+= (x.a==x.ai)?1:2; }
    int k=expand(s,ns,g), cur=ball4(g,k), fails=0;
    while(fails<stall){
      memcpy(t,s,sizeof(slot)*ns); int tn=ns;
      int i=rnd()%tn; int freed=(t[i].a==t[i].ai)?1:2;
      t[i]=randslot(freed);
      int used=(t[i].a==t[i].ai)?1:2;
      if(used!=freed){ fails++; continue; } /* keep degree exactly 8 */
      int dg=0; for(int j=0;j<tn;j++) dg+=(t[j].a==t[j].ai)?1:2;
      if(dg!=8) {fails++; continue;}
      k=expand(t,tn,g); int v=ball4(g,k);
      if(v>=cur || (T>0 && (rnd()%1000000)/1e6 < exp((v-cur)/T))){ if(v>cur) fails=0; else fails++; cur=v; memcpy(s,t,sizeof(slot)*tn); ns=tn; if(cur>best){best=cur; fprintf(stderr,"best=%d/%d\n",best,N);} }
      else fails++;
      if(cur==N){
        printf("HIT N=%d m=%d n=%d r=%d gens:",N,m,n,r);
        for(int j=0;j<k;j++) printf(" (%d,%d)",g[j]/n,g[j]%n);
        printf("\n"); fflush(stdout); return 0;
      }
    }
    if(cur>best){best=cur; fprintf(stderr,"restart %ld best=%d/%d\n",restarts,best,N);}
  }
  fprintf(stderr,"done: best=%d/%d restarts=%ld\n",best,N,restarts);
  return 2;
}
