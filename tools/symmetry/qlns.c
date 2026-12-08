// qlns: two-deletion codes invariant under a subgroup H of {id, r=reverse, c=complement, rc}.
// Builds the orbit-quotient conflict graph (orbits with an internal conflict dropped, weight=orbit size),
// then either solves max-weight independent set exactly (mode 0, small n) or runs weighted LNS
// with exact bitset branch-and-bound refills (mode 1), like lns2.
// Usage: qlns n gmask mode out seconds K nodelim seed [start_code]
//   gmask bits: 1=r, 2=c, 4=rc (closure taken)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
typedef uint64_t u64;
static int n,N; static uint32_t rs;
static uint32_t rnd(void){rs^=rs<<13;rs^=rs>>17;rs^=rs<<5;return rs;}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+t.tv_nsec*1e-9;}
static int del2(int x,int*out){int k=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){int lo=x&((1<<i)-1),mid=(x>>(i+1))&((1<<(j-i-1))-1),hi=x>>(j+1);int s=lo|(mid<<i)|(hi<<(j-1));int d=0;for(int t=0;t<k;t++)if(out[t]==s){d=1;break;}if(!d)out[k++]=s;}return k;}
static int rev(int x){int y=0;for(int i=0;i<n;i++)if(x>>i&1)y|=1<<(n-1-i);return y;}
static int img(int g,int x){ if(g&1)x=rev(x); if(g&2)x^=N-1; return x; } // g in 0..3: 1=r,2=c,3=rc
// ---- weighted max clique B&B on complement bitsets ----
static int SW; static u64 *Gc; static int *W;
static long nodes,nodelim; static int bestw,*bestset,*cur,bestk;
static void expand(u64*P,int sz,int cw,u64*pool){
  if(nodes++>nodelim)return;
  int cnt=0; static int lvb[1<<17],lbb[1<<17]; int *lv=lvb+0,*lb=lbb+0; // shared static ok: used before recursion? no -> allocate on pool
  int base=0; (void)base;
  // allocate per-depth arrays from heap
  int *v_=malloc(sizeof(int)*(SW*64)), *b_=malloc(sizeof(int)*(SW*64)); lv=v_; lb=b_;
  u64*U=pool,*Q=pool+SW; memcpy(U,P,8*SW); int acc=0;
  while(1){int any=0;for(int w=0;w<SW;w++)if(U[w]){any=1;break;} if(!any)break;
    memcpy(Q,U,8*SW); int mx=0; int st=cnt;
    for(int w=0;w<SW;w++)while(Q[w]){int b=__builtin_ctzll(Q[w]);int v=w*64+b;Q[w]&=Q[w]-1;U[w]&=~(1ULL<<b);
      u64*row=Gc+(size_t)v*SW;for(int x=w;x<SW;x++)Q[x]&=~row[x]; lv[cnt++]=v; if(W[v]>mx)mx=W[v];}
    acc+=mx; for(int i=st;i<cnt;i++)lb[i]=acc;}
  u64*NP=pool+2*SW;
  for(int i=cnt-1;i>=0;i--){
    if(cw+lb[i]<=bestw)break;
    int v=lv[i]; cur[sz]=v; u64*row=Gc+(size_t)v*SW; int any=0;
    for(int w=0;w<SW;w++){NP[w]=P[w]&row[w];if(NP[w])any=1;}
    if(!any){if(cw+W[v]>bestw){bestw=cw+W[v];bestk=sz+1;memcpy(bestset,cur,4*(sz+1));}}
    else expand(NP,sz+1,cw+W[v],NP+SW);
    if(nodes>nodelim)break;
    P[v>>6]&=~(1ULL<<(v&63));
  }
  free(v_);free(b_);
}
int Q_; int *qrep,*qw,*qid; int64_t *qoff; int *qadj;
int main(int argc,char**argv){
  n=atoi(argv[1]);N=1<<n;int gm=atoi(argv[2]);int mode=atoi(argv[3]);const char*outf=argv[4];double total=atof(argv[5]);int K=atoi(argv[6]);nodelim=atol(argv[7]);rs=atoi(argv[8])*2654435761u+7;
  const char*start=argc>9?argv[9]:NULL;
  int G[4],ng=0;{int have[4]={1,0,0,0};for(int g=1;g<4;g++){if(gm&(1<<(g-1)))have[g]=1;} // closure
    for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(have[a]&&have[b])have[a^b]=1; for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(have[a]&&have[b])have[a^b]=1;
    for(int g=0;g<4;g++)if(have[g])G[ng++]=g;}
  int M=1<<(n-2),buf[200];
  int *cnt=calloc(M+1,4);for(int x=0;x<N;x++){int k=del2(x,buf);for(int t=0;t<k;t++)cnt[buf[t]+1]++;}
  for(int s=0;s<M;s++)cnt[s+1]+=cnt[s];
  int *lst=malloc(4L*cnt[M]),*pos=malloc(4L*M);memcpy(pos,cnt,4L*M);
  for(int x=0;x<N;x++){int k=del2(x,buf);for(int t=0;t<k;t++)lst[pos[buf[t]]++]=x;}
  int64_t*off=malloc(8L*(N+1));int*mark=calloc(N,4);size_t cap=(size_t)N*256,E=0;int*adj=malloc(4*cap);off[0]=0;
  for(int x=0;x<N;x++){int k=del2(x,buf);for(int t=0;t<k;t++)for(int p=cnt[buf[t]];p<cnt[buf[t]+1];p++){int y=lst[p];if(y!=x&&mark[y]!=x+1){mark[y]=x+1;if(E==cap){cap*=2;adj=realloc(adj,4*cap);}adj[E++]=y;}}off[x+1]=E;}
  free(lst);free(cnt);free(pos);
  // orbits
  int*orb=malloc(4L*N);qid=malloc(4L*N);
  for(int x=0;x<N;x++){int m=x;for(int i=0;i<ng;i++){int y=img(G[i],x);if(y<m)m=y;}orb[x]=m;}
  for(int x=0;x<N;x++)qid[x]=-1;
  qrep=malloc(4L*N);qw=malloc(4L*N);Q_=0;
  for(int x=0;x<N;x++)if(orb[x]==x){ int el[4],ne=0;for(int i=0;i<ng;i++){int y=img(G[i],x);int d=0;for(int j=0;j<ne;j++)if(el[j]==y)d=1;if(!d)el[ne++]=y;}
    int bad=0;for(int a=0;a<ne&&!bad;a++)for(int64_t p=off[el[a]];p<off[el[a]+1];p++){int y=adj[p];for(int b=0;b<ne;b++)if(y==el[b])bad=1;}
    if(!bad){qid[x]=Q_;qrep[Q_]=x;qw[Q_]=ne;Q_++;}}
  // quotient adjacency
  qoff=malloc(8L*(Q_+1));size_t qc=(size_t)Q_*256,qe=0;qadj=malloc(4*qc);qoff[0]=0;memset(mark,0,4L*N);
  for(int q=0;q<Q_;q++){int x=qrep[q];for(int i=0;i<ng;i++){int e=img(G[i],x);for(int64_t p=off[e];p<off[e+1];p++){int o=qid[orb[adj[p]]];if(o>=0&&o!=q&&mark[o]!=q+1){mark[o]=q+1;if(qe==qc){qc*=2;qadj=realloc(qadj,4*qc);}qadj[qe++]=o;}}}qoff[q+1]=qe;}
  long totw=0;for(int q=0;q<Q_;q++)totw+=qw[q];
  fprintf(stderr,"n=%d group size %d, valid orbits %d (words %ld), quotient edges %zu\n",n,ng,Q_,totw,qe/2);
  free(adj);free(off);
  if(mode==2){FILE*o=fopen(outf,"wb");int64_t QE=qe;fwrite(&n,4,1,o);fwrite(&Q_,4,1,o);fwrite(&QE,8,1,o);fwrite(qrep,4,Q_,o);fwrite(qw,4,Q_,o);fwrite(qoff,8,Q_+1,o);fwrite(qadj,4,qe,o);
    int gg[4]={0};for(int i=0;i<ng;i++)gg[i]=G[i];fwrite(&ng,4,1,o);fwrite(gg,4,4,o);fclose(o);return 0;}
  W=malloc(4L*(Q_+1));
  if(mode==0){ // exact whole quotient
    SW=(Q_+63)/64;Gc=calloc((size_t)SW*Q_,8);
    // order vertices: by degree descending? keep natural; build complement
    for(int i=0;i<Q_;i++){u64*row=Gc+(size_t)i*SW;for(int w=0;w<SW;w++)row[w]=~0ULL;if(Q_%64)row[SW-1]=(1ULL<<(Q_%64))-1;row[i>>6]&=~(1ULL<<(i&63));
      for(int64_t p=qoff[i];p<qoff[i+1];p++){int j=qadj[p];row[j>>6]&=~(1ULL<<(j&63));} W[i]=qw[i];}
    u64*pool=malloc(8L*SW*3*(Q_+4));u64*P=pool;for(int w=0;w<SW;w++)P[w]=~0ULL;if(Q_%64)P[SW-1]=(1ULL<<(Q_%64))-1;
    bestset=malloc(4L*(Q_+1));cur=malloc(4L*(Q_+1));bestw=0;nodes=0;if(nodelim<=0)nodelim=1L<<62;
    double t0=now();expand(P,0,0,P+SW);
    printf("n=%d |H|=%d best=%d nodes=%ld exact=%d time=%.1f\n",n,ng,bestw,nodes,nodes<=nodelim,now()-t0);
    FILE*o=fopen(outf,"w");for(int i=0;i<bestk;i++){int x=qrep[bestset[i]];int el[4],ne=0;for(int g=0;g<ng;g++){int y=img(G[g],x);int d=0;for(int j=0;j<ne;j++)if(el[j]==y)d=1;if(!d)el[ne++]=y;}
      for(int j=0;j<ne;j++){for(int b=n-1;b>=0;b--)fputc('0'+((el[j]>>b)&1),o);fputc('\n',o);}}fclose(o);
    return 0;}
  // LNS weighted
  int*in=calloc(Q_,4),*tight=calloc(Q_,4);int size=0;
  if(start){FILE*f=fopen(start,"r");char line[64];while(fgets(line,64,f)){if(line[0]!='0'&&line[0]!='1')continue;int v=0;for(int b=0;b<n;b++)v=v*2+(line[b]-'0');int q=qid[orb[v]];if(q>=0&&!in[q]&&tight[q]==0){in[q]=1;size+=qw[q];for(int64_t p=qoff[q];p<qoff[q+1];p++)tight[qadj[p]]++;}}fclose(f);}
  // greedy fill: min degree first among free
  {int*ord=malloc(4L*Q_);for(int i=0;i<Q_;i++)ord[i]=i;for(int i=Q_-1;i>0;i--){int j=rnd()%(i+1);int t=ord[i];ord[i]=ord[j];ord[j]=t;}
   // sort by degree/weight ascending (stable-ish)
   int*key=malloc(4L*Q_);for(int i=0;i<Q_;i++)key[i]=(int)((qoff[i+1]-qoff[i])*4/qw[i]);
   // counting sort by key
   int mk=0;for(int i=0;i<Q_;i++)if(key[i]>mk)mk=key[i];int*c2=calloc(mk+2,4);for(int i=0;i<Q_;i++)c2[key[i]+1]++;for(int k=0;k<=mk;k++)c2[k+1]+=c2[k];int*o2=malloc(4L*Q_);for(int i=0;i<Q_;i++){int v=ord[i];o2[c2[key[v]]++]=v;}
   for(int i=0;i<Q_;i++){int q=o2[i];if(!in[q]&&tight[q]==0){in[q]=1;size+=qw[q];for(int64_t p=qoff[q];p<qoff[q+1];p++)tight[qadj[p]]++;}}
   free(ord);free(key);free(c2);free(o2);}
  fprintf(stderr,"start weight %d\n",size);
  int best=size;int*R=malloc(4L*Q_),*rem=calloc(Q_,4),*C=malloc(4L*Q_),*idx=malloc(4L*Q_),*nb=malloc(4L*Q_);for(int i=0;i<Q_;i++)idx[i]=-1;
  u64*pool=NULL;size_t poolsz=0;
  #define SAVE() do{FILE*o=fopen(outf,"w");for(int q=0;q<Q_;q++)if(in[q]){int x=qrep[q];int el[4],ne=0;for(int g=0;g<ng;g++){int y=img(G[g],x);int d=0;for(int j=0;j<ne;j++)if(el[j]==y)d=1;if(!d)el[ne++]=y;}for(int j=0;j<ne;j++){for(int b=n-1;b>=0;b--)fputc('0'+((el[j]>>b)&1),o);fputc('\n',o);}}fclose(o);}while(0)
  SAVE();
  double t0=now();long it=0;
  while(now()-t0<total){it++;
    int r=0,rw=0,s;do{s=rnd()%Q_;}while(!in[s]);R[r++]=s;rem[s]=1;rw+=qw[s];
    int guard=0;
    while(r<K&&guard++<10000){int a=R[rnd()%r];int64_t d=qoff[a+1]-qoff[a];if(!d)break;int w=qadj[qoff[a]+rnd()%d];
      for(int64_t p=qoff[w];p<qoff[w+1]&&r<K;p++){int u=qadj[p];if(in[u]&&!rem[u]){rem[u]=1;R[r++]=u;rw+=qw[u];}}}
    int c=0;
    for(int i=0;i<r;i++){int u=R[i];for(int64_t p=qoff[u];p<qoff[u+1];p++)tight[qadj[p]]--;}
    for(int i=0;i<r;i++){int u=R[i];if(idx[u]<0&&tight[u]==0){idx[u]=c;C[c++]=u;}for(int64_t p=qoff[u];p<qoff[u+1];p++){int w=qadj[p];if(!in[w]&&tight[w]==0&&idx[w]<0){idx[w]=c;C[c++]=w;}}}
    for(int i=c-1;i>0;i--){int j=rnd()%(i+1);int t=C[i];C[i]=C[j];C[j]=t;}for(int i=0;i<c;i++)idx[C[i]]=i;
    int got=-1;
    if(c<=6000){SW=(c+63)/64;Gc=realloc(Gc,8L*SW*c);
      for(int i=0;i<c;i++){u64*row=Gc+(size_t)i*SW;for(int w=0;w<SW;w++)row[w]=~0ULL;if(c%64)row[SW-1]=(1ULL<<(c%64))-1;row[i>>6]&=~(1ULL<<(i&63));W[i]=qw[C[i]];
        int u=C[i];for(int64_t p=qoff[u];p<qoff[u+1];p++){int j=idx[qadj[p]];if(j>=0)row[j>>6]&=~(1ULL<<(j&63));}}
      size_t need=(size_t)SW*3*(c+4);if(need>poolsz){pool=realloc(pool,8*need);poolsz=need;}
      u64*P=pool;for(int w=0;w<SW;w++)P[w]=~0ULL;if(c%64)P[SW-1]=(1ULL<<(c%64))-1;
      bestset=realloc(bestset,4L*(c+1));cur=realloc(cur,4L*(c+1));bestw=rw-1;bestk=0;nodes=0;
      expand(P,0,0,P+SW);
      if(bestw>=rw){got=bestw;for(int i=0;i<c;i++)nb[i]=0;for(int i=0;i<bestk;i++)nb[bestset[i]]=1;}}
    if(got>=rw){for(int i=0;i<r;i++)in[R[i]]=0;for(int i=0;i<c;i++)if(nb[i])in[C[i]]=1;
      for(int i=0;i<c;i++)if(nb[i]){int u=C[i];for(int64_t p=qoff[u];p<qoff[u+1];p++)tight[qadj[p]]++;}size+=got-rw;}
    else{for(int i=0;i<r;i++){int u=R[i];for(int64_t p=qoff[u];p<qoff[u+1];p++)tight[qadj[p]]++;}}
    for(int i=0;i<r;i++)rem[R[i]]=0;for(int i=0;i<c;i++)idx[C[i]]=-1;
    if(size>best){best=size;SAVE();fprintf(stderr,"[%.0fs it=%ld] best=%d\n",now()-t0,it,best);}
    if(it%20000==0)fprintf(stderr,"[%.0fs it=%ld] |R|=%d |C|=%d size=%d best=%d\n",now()-t0,it,r,c,size,best);
  }
  printf("%d\n",best);return 0;}
