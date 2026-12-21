/*
 * cayley_search.c - random search for large Cayley graphs of degree <= 8 and
 * diameter <= 4 on metacyclic groups G = Z_m x|_r Z_n (order N = m*n).
 *
 * Group law: (x,y)(u,v) = (x+u mod m, y*r^u + v mod n), with r^m = 1 (mod n).
 * A Cayley graph is vertex-transitive, so one BFS from the identity gives
 * the diameter.
 *
 * Usage: ./cayley_search Nmin Nmax trials_per_group seed
 * Prints every hit (diameter <= 4) as: N m n r generators...
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static uint64_t rs;
static inline uint64_t rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }

static int m, n, r, N;
static int *rpow;               /* r^u mod n, u in [0,m) */
static int *mul;                /* mul[g*N + i] = i * gen_g   (right mult) */
static unsigned char *dist;
static int *queue;

static inline int prod(int a, int b){
    int x=a/n, y=a%n, u=b/n, v=b%n;
    return ((x+u)%m)*n + (int)(((long)y*rpow[u] + v) % n);
}
static int inv(int a){
    int x=a/n, y=a%n; int u=(m-x)%m;
    /* (x,y)(u,v)=(0,0): v = -y*r^u */
    int v = (int)((n - ((long)y*rpow[u])%n)%n);
    return u*n+v;
}

/* returns number of vertices within distance 4 of identity */
static int ball4(int ngen){
    memset(dist, 255, N);
    int h=0,t=0; queue[t++]=0; dist[0]=0;
    while(h<t){
        int a=queue[h++]; int d=dist[a];
        if(d==4) continue;
        for(int g=0; g<ngen; g++){
            int b=mul[g*N+a];
            if(dist[b]==255){ dist[b]=d+1; queue[t++]=b; }
        }
    }
    return t;
}

int main(int argc, char **argv){
    if(argc<5){ fprintf(stderr,"usage: %s Nmin Nmax trials seed\n",argv[0]); return 1; }
    int Nmin=atoi(argv[1]), Nmax=atoi(argv[2]); long trials=atol(argv[3]);
    rs = 88172645463325252ULL ^ (uint64_t)atoll(argv[4])*2654435761ULL;
    mul = malloc(sizeof(int)*8*Nmax); dist=malloc(Nmax); queue=malloc(sizeof(int)*Nmax);
    rpow = malloc(sizeof(int)*Nmax);
    int gens[8];
    for(N=Nmin; N<=Nmax; N++){
        int best=0;
        for(m=1; m<=N; m++){
            if(N%m) continue; n=N/m;
            for(r=1; r<n || (n==1 && r==1); r++){
                if(n>1){ int g=1,a=r,b=n; while(b){int tt=a%b;a=b;b=tt;} if(a!=1) continue; }
                long p=1; for(int i=0;i<m;i++) p=p*r%n;
                if(n>1 && p!=1) continue;
                if(r>1 && n>1){ /* skip r with same subgroup? keep all, cheap */ }
                p=1%n; for(int u=0;u<m;u++){ rpow[u]=(int)p; p=p*r%(n>1?n:1); }
                if(n==1) for(int u=0;u<m;u++) rpow[u]=0;
                for(long tr=0; tr<trials; tr++){
                    /* build symmetric generating set of size exactly 8 */
                    int k=0, tries=0;
                    while(k<8 && tries<100){
                        tries++;
                        int a=1+rnd()%(N-1); int ai=inv(a);
                        int dup=0; for(int j=0;j<k;j++) if(gens[j]==a) dup=1;
                        if(dup) continue;
                        if(ai==a){ gens[k++]=a; }
                        else if(k<=6){ gens[k++]=a; gens[k++]=ai; }
                    }
                    if(k<8) continue;
                    for(int g=0; g<8; g++) for(int i=0;i<N;i++) mul[g*N+i]=prod(i,gens[g]);
                    int b=ball4(8);
                    if(b>best) best=b;
                    if(b==N){
                        printf("HIT N=%d m=%d n=%d r=%d gens:",N,m,n,r);
                        for(int g=0;g<8;g++) printf(" (%d,%d)",gens[g]/n,gens[g]%n);
                        printf("\n"); fflush(stdout);
                        goto nextN;
                    }
                }
                if(n==1) break;
            }
        }
        fprintf(stderr,"N=%d no hit, best ball=%d\n",N,best);
        nextN:;
    }
    return 0;
}
