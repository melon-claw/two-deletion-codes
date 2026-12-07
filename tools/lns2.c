// lns2: large-neighbourhood search for binary two-deletion-correcting codes.
// Keeps the full conflict graph of {0,1}^n in memory, repeatedly removes a local cluster R of
// the current code, collects every word free of the kept codewords, and solves maximum
// independent set on that subgraph exactly in-process (maximum clique in the complement,
// bitset branch-and-bound with a greedy-colouring bound and a node limit). Adopts the
// result when it is not smaller; a strictly larger code is written to the output file.
// Build: gcc -O3 -march=native -o lns2 lns2.c
// Usage: lns2 n start_code.txt out_code.txt k_remove seconds_total node_limit seed
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
static int n,N; static uint32_t rs;
static uint32_t rnd(void){rs^=rs<<13;rs^=rs>>17;rs^=rs<<5;return rs;}
static int del2(int x,int*out){int k=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){int lo=x&((1<<i)-1),mid=(x>>(i+1))&((1<<(j-i-1))-1),hi=x>>(j+1);int s=lo|(mid<<i)|(hi<<(j-1));int d=0;for(int t=0;t<k;t++)if(out[t]==s){d=1;break;}if(!d)out[k++]=s;}return k;}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+t.tv_nsec*1e-9;}
static int cmpi(const void*a,const void*b){return *(int*)a-*(int*)b;}
int64_t *off; int *adj; int *in,*tight;

typedef uint64_t u64;
static int SW; static u64 *Gc; // complement adjacency rows (bitsets) of the subgraph
static long nodes, nodelim; static int bestsz, *bestset, *cur;
static void expand(u64 *P, int sz, int depth, u64 *pool){
  if(nodes++>nodelim) return;
  int c=0; u64 *U=pool, *Q=pool+SW, *nextpool=pool+2*SW; int *order=(int*)(nextpool+SW*0)+0;
  (void)order;
  // colour P: classes independent in the complement
  int cnt=0; static int ordv[1<<16], ordc[1<<16]; int base=depth*0; (void)base;
  int lv[4096], lc[4096];
  memcpy(U,P,8*SW); int k=0;
  while(1){ int any=0; for(int w=0;w<SW;w++) if(U[w]){any=1;break;} if(!any)break; k++;
    memcpy(Q,U,8*SW);
    for(int w=0;w<SW;w++) while(Q[w]){ int b=__builtin_ctzll(Q[w]); int v=w*64+b; Q[w]&=Q[w]-1; U[w]&=~(1ULL<<b);
      u64 *row=Gc+(size_t)v*SW; for(int x=w;x<SW;x++) Q[x]&=~row[x]; lv[cnt]=v; lc[cnt]=k; cnt++; } }
  (void)ordv;(void)ordc;(void)c;
  u64 *NP=nextpool;
  for(int i=cnt-1;i>=0;i--){
    if(sz+lc[i]<=bestsz) return;
    int v=lv[i]; cur[sz]=v;
    u64 *row=Gc+(size_t)v*SW; int any=0;
    for(int w=0;w<SW;w++){NP[w]=P[w]&row[w]; if(NP[w])any=1;}
    if(!any){ if(sz+1>bestsz){bestsz=sz+1; memcpy(bestset,cur,4*(sz+1));} }
    else expand(NP,sz+1,depth+1,NP+SW);
    if(nodes>nodelim) return;
    P[v>>6]&=~(1ULL<<(v&63));
  }
}

static void save(const char*f){FILE*o=fopen(f,"w");for(int v=0;v<N;v++)if(in[v]){for(int b=n-1;b>=0;b--)fputc('0'+((v>>b)&1),o);fputc('\n',o);}fclose(o);}
int main(int argc,char**argv){
  n=atoi(argv[1]);N=1<<n;int M=1<<(n-2);const char*start=argv[2],*outf=argv[3];int K=atoi(argv[4]);
  double total=atof(argv[5]);nodelim=atol(argv[6]);rs=atoi(argv[7])*2654435761u+7;
  int buf[200];
  int *cnt=calloc(M+1,4);for(int x=0;x<N;x++){int k=del2(x,buf);for(int t=0;t<k;t++)cnt[buf[t]+1]++;}
  for(int s=0;s<M;s++)cnt[s+1]+=cnt[s];
  int *lst=malloc(4L*cnt[M]),*pos=malloc(4L*M);memcpy(pos,cnt,4L*M);
  for(int x=0;x<N;x++){int k=del2(x,buf);for(int t=0;t<k;t++)lst[pos[buf[t]]++]=x;}
  off=malloc(8L*(N+1));int *mark=calloc(N,4);size_t cap=(size_t)N*1024,E=0;adj=malloc(4*cap);off[0]=0;
  for(int x=0;x<N;x++){int k=del2(x,buf);for(int t=0;t<k;t++)for(int p=cnt[buf[t]];p<cnt[buf[t]+1];p++){int y=lst[p];if(y!=x&&mark[y]!=x+1){mark[y]=x+1;if(E==cap){cap*=2;adj=realloc(adj,4*cap);}adj[E++]=y;}}off[x+1]=E;}
  free(lst);free(cnt);free(pos);
  in=calloc(N,4);tight=calloc(N,4);
  FILE*f=fopen(start,"r");char line[64];int size=0;while(fgets(line,64,f)){if(line[0]!='0'&&line[0]!='1')continue;int v=0;for(int b=0;b<n;b++)v=v*2+(line[b]-'0');in[v]=1;size++;}fclose(f);
  for(int v=0;v<N;v++)if(in[v])for(int64_t p=off[v];p<off[v+1];p++)tight[adj[p]]++;
  fprintf(stderr,"n=%d start=%d edges=%zu\n",n,size,E);
  int best=size; int *R=malloc(4L*N),*rem=calloc(N,4),*C=malloc(4L*N),*idx=malloc(4L*N); for(int v=0;v<N;v++)idx[v]=-1;
  
  int *nb=malloc(4L*N); double t0=now(); long it=0, exact=0;
  while(now()-t0<total){
    it++;
    // choose cluster R: start from a random codeword, grow through 2-hop neighbourhood
    int r=0; int s; do{s=rnd()%N;}while(!in[s]); R[r++]=s; rem[s]=1;
    while(r<K){ int a=R[rnd()%r]; int64_t d=off[a+1]-off[a]; int w=adj[off[a]+rnd()%d]; // a neighbour word of a codeword
      for(int64_t p=off[w];p<off[w+1]&&r<K;p++){int u=adj[p];if(in[u]&&!rem[u]){rem[u]=1;R[r++]=u;}} }
    // candidate set: words with no neighbour among kept codewords
    int c=0;
    for(int i=0;i<r;i++){int u=R[i]; for(int64_t p=off[u];p<off[u+1];p++)tight[adj[p]]--;}
    for(int i=0;i<r;i++){int u=R[i]; if(idx[u]<0&&tight[u]==0){idx[u]=c;C[c++]=u;} for(int64_t p=off[u];p<off[u+1];p++){int w=adj[p]; if(!in[w]&&tight[w]==0&&idx[w]<0){idx[w]=c;C[c++]=w;}}}
    // shuffle candidate order (diversity), then build complement bitsets
    for(int i=c-1;i>0;i--){int j=rnd()%(i+1);int t=C[i];C[i]=C[j];C[j]=t;} for(int i=0;i<c;i++)idx[C[i]]=i;
    int got=-1; long ec=0;
    if(c<=4000){
      SW=(c+63)/64; Gc=realloc(Gc,8L*SW*c); 
      for(int i=0;i<c;i++){u64*row=Gc+(size_t)i*SW; for(int w=0;w<SW;w++)row[w]=~0ULL; if(c%64) row[SW-1]=(1ULL<<(c%64))-1; row[i>>6]&=~(1ULL<<(i&63));
        int u=C[i]; for(int64_t p=off[u];p<off[u+1];p++){int j=idx[adj[p]]; if(j>=0){row[j>>6]&=~(1ULL<<(j&63)); ec++;}}}
      static u64 *pool=NULL; static size_t poolsz=0; size_t need=(size_t)SW*2*(c+4)+SW; if(need>poolsz){pool=realloc(pool,8*need);poolsz=need;}
      u64 *P=pool; for(int w=0;w<SW;w++)P[w]=~0ULL; if(c%64)P[SW-1]=(1ULL<<(c%64))-1;
      bestset=realloc(bestset,4L*(c+1)); cur=realloc(cur,4L*(c+1)); bestsz=r-1; nodes=0;
      expand(P,0,0,P+SW);
      if(bestsz>=r){ got=bestsz; for(int i=0;i<c;i++)nb[i]=0; for(int i=0;i<bestsz;i++)nb[bestset[i]]=1; }
      if(nodes<=nodelim) exact++;
    }
    ec/=2;
    if(got>=r){ // adopt: remove R, add new set
      for(int i=0;i<r;i++){in[R[i]]=0;}
      for(int i=0;i<c;i++)if(nb[i]){int u=C[i];in[u]=1;}
      for(int i=0;i<c;i++)if(nb[i]){int u=C[i];for(int64_t p=off[u];p<off[u+1];p++)tight[adj[p]]++;}
      size+=got-r;
    } else { for(int i=0;i<r;i++){int u=R[i];for(int64_t p=off[u];p<off[u+1];p++)tight[adj[p]]++;} }
    for(int i=0;i<r;i++)rem[R[i]]=0; for(int i=0;i<c;i++)idx[C[i]]=-1;
    if(size>best){best=size;save(outf);}
    if(it%500==0||got>r) fprintf(stderr,"[%.0fs it=%ld exact=%ld] |R|=%d |C|=%d edges=%ld got=%d size=%d best=%d\n",now()-t0,it,exact,r,c,ec,got,size,best);
  }
  if(size>=best)save(outf);
  printf("%d\n",best);return 0;}
