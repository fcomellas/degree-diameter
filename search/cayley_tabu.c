/*
 * cayley_tabu.c - tabu search for degree-8, diameter-4 Cayley graphs on
 * Z_m x|_r Z_n with S = {a1^±1, a2^±1, a3^±1, a4^±1} (four non-involutions).
 *
 * Each step evaluates every replacement of one generator a_i by any other
 * group element (4 * N neighbours) and moves to the best non-tabu neighbour
 * (aspiration: a new global best is always allowed). The objective is
 * |ball of radius 4| * N + |ball of radius 3|, so ties on the main count are
 * broken in favour of a denser ball of radius 3.
 *
 * Usage: ./cayley_tabu m n r seconds seed [tenure] [restart_after]
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static int m,n,r,N,*rpow,*mt,*invt,*queue; static unsigned char *dist;

static long eval(const int *a){
  int g[8]; for(int i=0;i<4;i++){ g[2*i]=a[i]; g[2*i+1]=invt[a[i]]; }
  memset(dist,255,N); int h=0,t=0,t3=0; queue[t++]=0; dist[0]=0;
  while(h<t){ int x=queue[h++], d=dist[x]; if(d==4) continue; if(d==3 && !t3) t3=t;
    const int *row=mt+(long)x*N;
    for(int j=0;j<8;j++){ int y=row[g[j]]; if(dist[y]==255){ dist[y]=d+1; queue[t++]=y; } } }
  /* t3 = vertices with dist <= 3 (first time we pop a distance-3 vertex, all
     dist<=3 vertices are already enqueued) */
  return (long)t*N + t3;
}

int main(int argc,char**argv){
  if(argc<6){ fprintf(stderr,"usage: %s m n r seconds seed [tenure] [restart_after]\n",argv[0]); return 1; }
  m=atoi(argv[1]); n=atoi(argv[2]); r=atoi(argv[3]); double secs=atof(argv[4]);
  rs=0x9E3779B97F4A7C15ULL^((uint64_t)atoll(argv[5])*0xBF58476D1CE4E5B9ULL);
  int tenure=argc>6?atoi(argv[6]):30, restart_after=argc>7?atoi(argv[7]):300;
  N=m*n; rpow=malloc(sizeof(int)*m); long p=1%n;
  for(int u=0;u<m;u++){ rpow[u]=(int)p; p=p*r%n; }
  if(p!=1%n){ fprintf(stderr,"bad r\n"); return 1; }
  mt=malloc(sizeof(int)*(long)N*N); invt=malloc(sizeof(int)*N);
  for(int a=0;a<N;a++){ int x=a/n,y=a%n;
    for(int b=0;b<N;b++){ int u=b/n,v=b%n; mt[(long)a*N+b]=((x+u)%m)*n+(int)(((long)y*rpow[u]+v)%n); }
    int u=(m-x)%m; invt[a]=u*n+(int)((n-((long)y*rpow[u])%n)%n); }
  queue=malloc(sizeof(int)*N); dist=malloc(N);
  int *tabu=calloc(N,sizeof(int)); /* step until which element is tabu */
  clock_t t0=clock(); long gbest=0; int restarts=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
    restarts++; int a[4];
    for(int i=0;i<4;i++){ do a[i]=1+rnd()%(N-1); while(invt[a[i]]==a[i]); }
    long cur=eval(a), rbest=cur; int since=0; memset(tabu,0,sizeof(int)*N);
    for(int step=1; since<restart_after && (double)(clock()-t0)/CLOCKS_PER_SEC<secs; step++){
      long bv=-1; int bi=-1,bx=-1,nt=0;
      for(int i=0;i<4;i++){ int old=a[i];
        for(int x=1;x<N;x++){ if(x==old||invt[x]==x) continue;
          int dupl=0; for(int j=0;j<4;j++) if(j!=i && (a[j]==x||a[j]==invt[x])) dupl=1;
          if(dupl) continue;
          a[i]=x; long v=eval(a); a[i]=old;
          int is_tabu = tabu[x]>step;
          if(is_tabu && v<=gbest) continue;
          if(v>bv){ bv=v; bi=i; bx=x; nt=1; }
          else if(v==bv && (rnd()% (++nt))==0){ bi=i; bx=x; }
        } }
      if(bi<0) break;
      int old=a[bi]; tabu[old]=step+tenure; tabu[invt[old]]=step+tenure;
      a[bi]=bx; cur=bv;
      if(cur>rbest){ rbest=cur; since=0; } else since++;
      if(cur>gbest){ gbest=cur;
        fprintf(stderr,"[%.0fs restart %d step %d] best ball4=%ld/%d ball3=%ld\n",
          (double)(clock()-t0)/CLOCKS_PER_SEC,restarts,step,gbest/N,N,gbest%N); }
      if(cur/N==N){
        printf("HIT N=%d m=%d n=%d r=%d gens:",N,m,n,r);
        for(int i=0;i<4;i++) printf(" (%d,%d)^{+-1}",a[i]/n,a[i]%n);
        printf("\n"); fflush(stdout); return 0; }
    }
  }
  fprintf(stderr,"done: best ball4=%ld/%d restarts=%d\n",gbest/N,N,restarts);
  return 2;
}
