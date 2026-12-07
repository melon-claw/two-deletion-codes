// Two-deletion code search: build the conflict graph on {0,1}^n (x~y iff their
// 2-deletion balls meet), greedy min-degree independent set, then ARW-style
// iterated local search with (1,2)-swaps. Usage: search n seconds seed outfile
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
static int n, N, M;
static uint32_t rng_s;
static uint32_t rnd(void){ rng_s^=rng_s<<13; rng_s^=rng_s>>17; rng_s^=rng_s<<5; return rng_s; }
static int del2(int x, int *out){ // all (n-2)-subsequences, bit i = position i from LSB
  int k=0;
  for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
    // delete positions i<j
    int lo = x & ((1<<i)-1);
    int mid = (x>>(i+1)) & ((1<<(j-i-1))-1);
    int hi = x>>(j+1);
    int s = lo | (mid<<i) | (hi<<(j-1));
    int dup=0; for(int t=0;t<k;t++) if(out[t]==s){dup=1;break;}
    if(!dup) out[k++]=s;
  }
  return k;
}
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }
int main(int argc,char**argv){
  n=atoi(argv[1]); double secs=atof(argv[2]); rng_s=atoi(argv[3])*2654435761u+1; const char*outf=argv[4];
  N=1<<n; M=1<<(n-2);
  int *buf=malloc(sizeof(int)*200);
  // index sub -> words
  int *cnt=calloc(M+1,sizeof(int));
  for(int x=0;x<N;x++){int k=del2(x,buf); for(int t=0;t<k;t++) cnt[buf[t]+1]++;}
  for(int s=0;s<M;s++) cnt[s+1]+=cnt[s];
  int *lst=malloc(sizeof(int)*cnt[M]); int *pos=malloc(sizeof(int)*M); memcpy(pos,cnt,sizeof(int)*M);
  for(int x=0;x<N;x++){int k=del2(x,buf); for(int t=0;t<k;t++) lst[pos[buf[t]]++]=x;}
  // adjacency CSR
  int64_t *off=malloc(sizeof(int64_t)*(N+1)); int *mark=calloc(N,sizeof(int)); 
  size_t cap=(size_t)N*512, E=0; int *adj=malloc(sizeof(int)*cap);
  off[0]=0;
  for(int x=0;x<N;x++){
    int k=del2(x,buf);
    for(int t=0;t<k;t++) for(int p=cnt[buf[t]];p<cnt[buf[t]+1];p++){int y=lst[p]; if(y!=x && mark[y]!=x+1){mark[y]=x+1; if(E==cap){cap*=2; adj=realloc(adj,sizeof(int)*cap);} adj[E++]=y;}}
    off[x+1]=E;
  }
  fprintf(stderr,"n=%d edges(dir)=%zu avgdeg=%.1f\n",n,E,(double)E/N);
  // greedy min degree
  int *deg=malloc(sizeof(int)*N), *alive=malloc(sizeof(int)*N), *in=calloc(N,sizeof(int));
  int maxd=0; for(int x=0;x<N;x++){deg[x]=off[x+1]-off[x]; alive[x]=1; if(deg[x]>maxd)maxd=deg[x];}
  int *head=malloc(sizeof(int)*(maxd+1)),*nx=malloc(sizeof(int)*N),*pv=malloc(sizeof(int)*N);
  for(int d=0;d<=maxd;d++)head[d]=-1;
  // random insertion order for tie breaking
  int *perm=malloc(sizeof(int)*N); for(int i=0;i<N;i++)perm[i]=i; for(int i=N-1;i>0;i--){int j=rnd()%(i+1);int t=perm[i];perm[i]=perm[j];perm[j]=t;}
  #define LINK(v) do{int d_=deg[v]; pv[v]=-1; nx[v]=head[d_]; if(head[d_]>=0)pv[head[d_]]=v; head[d_]=v;}while(0)
  #define UNLINK(v) do{int d_=deg[v]; if(pv[v]>=0)nx[pv[v]]=nx[v]; else head[d_]=nx[v]; if(nx[v]>=0)pv[nx[v]]=pv[v];}while(0)
  for(int i=0;i<N;i++) LINK(perm[i]);
  int size=0, d=0, left=N;
  while(left>0){
    while(head[d]<0) d++;
    int v=head[d]; UNLINK(v); alive[v]=0; left--; in[v]=1; size++;
    for(int64_t p=off[v];p<off[v+1];p++){int u=adj[p]; if(!alive[u])continue; UNLINK(u); alive[u]=0; left--;
      for(int64_t q=off[u];q<off[u+1];q++){int w=adj[q]; if(alive[w]){UNLINK(w); deg[w]--; LINK(w); if(deg[w]<d)d=deg[w];}}}
    if(d>0)d--; 
  }
  fprintf(stderr,"greedy size=%d\n",size);
  // ILS: tight[v] = # solution neighbours
  int *tight=calloc(N,sizeof(int));
  for(int v=0;v<N;v++) if(in[v]) for(int64_t p=off[v];p<off[v+1];p++) tight[adj[p]]++;
  int best=size; int *bestin=malloc(sizeof(int)*N); memcpy(bestin,in,sizeof(int)*N);
  #define ADD(v) do{in[v]=1;size++;for(int64_t p_=off[v];p_<off[v+1];p_++)tight[adj[p_]]++;}while(0)
  #define REM(v) do{in[v]=0;size--;for(int64_t p_=off[v];p_<off[v+1];p_++)tight[adj[p_]]--;}while(0)
  int *cand=malloc(sizeof(int)*N);
  double t0=now(); long it=0;
  while(now()-t0<secs){
    it++;
    // perturb: force-insert a random non-solution vertex (sometimes 2)
    int k= (rnd()%(2*best)==0)?2:1;
    for(int r=0;r<k;r++){
      int v; do{v=rnd()%N;}while(in[v]);
      for(int64_t p=off[v];p<off[v+1];p++){int u=adj[p]; if(in[u]) REM(u);}
      ADD(v);
    }
    // local search: free vertices + (1,2)-swaps until none
    int improved=1;
    while(improved){
      improved=0;
      // add free vertices (tight==0)
      for(int v=0;v<N;v++) if(!in[v]&&tight[v]==0){ADD(v);improved=1;}
      // (1,2) swaps
      for(int x=0;x<N && !improved;x++){ if(!in[x])continue;
        int c=0; for(int64_t p=off[x];p<off[x+1];p++){int u=adj[p]; if(!in[u]&&tight[u]==1)cand[c++]=u;}
        if(c<2)continue;
        for(int a=0;a<c && !improved;a++){
          int u=cand[a];
          // mark u's neighbours
          for(int64_t p=off[u];p<off[u+1];p++) mark[adj[p]]=-7;
          for(int b=a+1;b<c;b++){int w=cand[b]; if(mark[w]!=-7){ REM(x); ADD(u); ADD(w); improved=1; break;}}
          for(int64_t p=off[u];p<off[u+1];p++) mark[adj[p]]=0;
        }
      }
    }
    if(size>best){best=size; memcpy(bestin,in,sizeof(int)*N); fprintf(stderr,"[%.0fs it=%ld] best=%d\n",now()-t0,it,best);
      FILE*f=fopen(outf,"w"); for(int v=0;v<N;v++) if(bestin[v]){for(int b=n-1;b>=0;b--)fputc('0'+((v>>b)&1),f); fputc('\n',f);} fclose(f);}
    else if(size < best - 1 - (int)(rnd()%3)){ // restart from best
      for(int v=0;v<N;v++){ if(in[v]&&!bestin[v]) REM(v);} for(int v=0;v<N;v++){ if(!in[v]&&bestin[v]) ADD(v);} }
  }
  FILE*f=fopen(outf,"w"); for(int v=0;v<N;v++) if(bestin[v]){for(int b=n-1;b>=0;b--)fputc('0'+((v>>b)&1),f); fputc('\n',f);} fclose(f);
  fprintf(stderr,"done best=%d iters=%ld\n",best,it);
  printf("%d\n",best);
  return 0;
}
