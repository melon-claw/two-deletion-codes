// qtabu: tabu.c (k-fixed conflict-minimising tabu, from tools/metaheur) run on a symmetry-quotient
// graph dumped by `qlns n g 2 file`. Vertices = conflict-free orbits; a feasible orbit set expands to a code.
// Usage: qtabu quot.bin start_code out_prefix seconds seed tt tr pn
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
static int n,N,Nw; static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd64(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline uint32_t rnd(void){return (uint32_t)(rnd64()>>32);}
static inline double rnd01(void){return (rnd64()>>11)*(1.0/9007199254740992.0);}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+t.tv_nsec*1e-9;}
static int64_t *off; static int *adj; static int64_t E; static int *qrep,*qw,ng,G[4];
static int rev(int x){int y=0;for(int i=0;i<n;i++)if(x>>i&1)y|=1<<(n-1-i);return y;}
static int img(int g,int x){ if(g&1)x=rev(x); if(g&2)x^=Nw-1; return x; }
static int *in,*c,*S,*Spos,k; static long *tabu; static long step;
static int *bpos,*bkt[5],bsz[5]; static int *cfpos,*cf,ncf; static int F,Wt;
#define MB 4
static void bdel(int x){int b=c[x]; if(b>MB||in[x])return; int p=bpos[x]; int y=bkt[b][--bsz[b]]; bkt[b][p]=y; bpos[y]=p;}
static void bins(int x){int b=c[x]; if(b>MB||in[x])return; bpos[x]=bsz[b]; bkt[b][bsz[b]++]=x;}
static void cfupd(int x){ int want=in[x]&&c[x]>0; if(want&&cfpos[x]<0){cfpos[x]=ncf;cf[ncf++]=x;} else if(!want&&cfpos[x]>=0){int p=cfpos[x];int y=cf[--ncf];cf[p]=y;cfpos[y]=p;cfpos[x]=-1;} }
static void addS(int u){ bdel(u); in[u]=1; Spos[u]=k; S[k++]=u; F+=c[u]; Wt+=qw[u];
  for(int64_t p=off[u];p<off[u+1];p++){int x=adj[p]; bdel(x); c[x]++; bins(x); if(in[x])cfupd(x);} cfupd(u);}
static void delS(int u){ in[u]=0; int p=Spos[u]; int y=S[--k]; S[p]=y; Spos[y]=p; F-=c[u]; Wt-=qw[u];
  for(int64_t q=off[u];q<off[u+1];q++){int x=adj[q]; bdel(x); c[x]--; bins(x); if(in[x])cfupd(x);} cfupd(u); bins(u);}
static unsigned *mk; static unsigned mkv;
static void save(const char*fn){char tmp[300];sprintf(tmp,"%s.tmp",fn);FILE*o=fopen(tmp,"w");
  for(int q=0;q<N;q++)if(in[q]){int x=qrep[q];int el[4],ne=0;for(int g=0;g<ng;g++){int y=img(G[g],x);int d=0;for(int j=0;j<ne;j++)if(el[j]==y)d=1;if(!d)el[ne++]=y;}
    for(int j=0;j<ne;j++){for(int b=n-1;b>=0;b--)fputc('0'+((el[j]>>b)&1),o);fputc('\n',o);}}fclose(o);rename(tmp,fn);}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"rb"); fread(&n,4,1,f);fread(&N,4,1,f);fread(&E,8,1,f);Nw=1<<n;
  qrep=malloc(4L*N);qw=malloc(4L*N);off=malloc(8L*(N+1));adj=malloc(4L*E);
  fread(qrep,4,N,f);fread(qw,4,N,f);fread(off,8,N+1,f);fread(adj,4,E,f);fread(&ng,4,1,f);fread(G,4,4,f);fclose(f);
  const char*outp=argv[3]; double T=atof(argv[4]); rs^=atol(argv[5])*0x9E3779B97F4A7C15ULL; for(int i=0;i<10;i++)rnd();
  int tt=atoi(argv[6]), tr=atoi(argv[7]); double pn=atof(argv[8]);
  in=calloc(N,4);c=calloc(N,4);Spos=calloc(N,4);S=malloc(4L*N);tabu=calloc(N,8);mk=calloc(N,4);
  bpos=malloc(4L*N);for(int i=0;i<=MB;i++)bkt[i]=malloc(4L*N);cfpos=malloc(4L*N);cf=malloc(4L*N);
  for(int x=0;x<N;x++){cfpos[x]=-1;} for(int x=0;x<N;x++) bins(x);
  // start: orbits whose all members are in the start code
  int *qid=malloc(4L*Nw); for(int x=0;x<Nw;x++)qid[x]=-1; for(int q=0;q<N;q++)qid[qrep[q]]=q;
  char*inw=calloc(Nw,1); {FILE*g=fopen(argv[2],"r"); char line[80]; if(g){while(fgets(line,80,g)){if(line[0]!='0'&&line[0]!='1')continue;int v=0;for(int b=0;b<n;b++)v=v*2+(line[b]-'0');inw[v]=1;}fclose(g);}}
  for(int x=0;x<Nw;x++)if(inw[x]){int m=x;for(int i=0;i<ng;i++){int y=img(G[i],x);if(y<m)m=y;} int q=qid[m]; if(q<0||in[q])continue;
    int all=1;for(int i=0;i<ng;i++)if(!inw[img(G[i],x)])all=0; if(all) addS(q);}
  int k0=k; fprintf(stderr,"start orbits %d weight %d F=%d\n",k,Wt,F);
  int best=0,bestF=1<<30; double t0=now(); int cu[4096],cv[4096];
  while(1){
    if(F==0){ if(Wt>best){best=Wt; char fn[256];sprintf(fn,"%s_%d.txt",outp,Wt);save(fn);} fprintf(stderr,"[%.0fs step=%ld] FEASIBLE orbits=%d weight=%d\n",now()-t0,step,k,Wt);
      int x=-1; for(int b=0;b<=MB&&x<0;b++) if(bsz[b]) x=bkt[b][rnd()%bsz[b]]; addS(x); bestF=F; continue; }
    if(now()-t0>T) break;
    for(int rep=0;rep<1000&&F>0;rep++){ step++;
      int bu=-1,bv=-1,bd=1<<30,nb=0;
      if(rnd01()<pn){ bu=cf[rnd()%ncf]; int b=0; while(b<=MB&&!bsz[b])b++; int b2=b+(rnd()%2); if(b2>MB||!bsz[b2])b2=b; bv=bkt[b2][rnd()%bsz[b2]]; }
      else for(int i=0;i<ncf;i++){ int u=cf[i]; mkv++; for(int64_t p=off[u];p<off[u+1];p++) mk[adj[p]]=mkv;
        for(int b=0;b<=MB;b++){ if(b-1-c[u]>bd) break; for(int j=0;j<bsz[b];j++){ int v=bkt[b][j]; int d=b-(mk[v]==mkv)-c[u];
          if(d>bd) continue; int tb = tabu[v]>step; if(tb && !(F+d<bestF)) continue;
          if(d<bd){bd=d;nb=0;} if(nb<4096){cu[nb]=u;cv[nb]=v;nb++;} } } }
      if(bu<0){ if(nb==0) continue; int t=rnd()%nb; bu=cu[t]; bv=cv[t]; }
      delS(bu); addS(bv); tabu[bu]=step+tt+(tr?rnd()%tr:0);
      if(F<bestF) bestF=F;
    }
    static double lastp=0; if(now()-lastp>60){lastp=now(); fprintf(stderr,"[%.0fs step=%ld] orbits=%d w=%d best=%d F=%d bestF=%d\n",now()-t0,step,k,Wt,best,F,bestF);}
  }
  printf("%d\n",best); (void)k0; return 0; }
