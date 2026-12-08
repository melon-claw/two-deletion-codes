// Tabucol-style k-fixed tabu search for max independent set (two-deletion codes).
// S fixed size k; minimise conflict edges F. Move = swap (u in S with c[u]>0) out, (v outside, c[v]<=3) in;
// best non-tabu swap (ties random), aspiration if F_new < best F. Tenure: removed v tabu for tt + rand(tr) steps.
// Optional SA-like noise: with prob pn choose random swap among conflicted u / low-c v.
// Usage: tabu n start out_prefix seconds seed tt tr pn
#include "g.h"
static int *in,*c,*S,*Spos,k; static long *tabu; static long step;
static int *bpos,*bkt[5],bsz[5]; static int *cfpos,*cf,ncf; static int F;
#define MB 4
static void bdel(int x){int b=c[x]; if(b>MB||in[x])return; int p=bpos[x]; int y=bkt[b][--bsz[b]]; bkt[b][p]=y; bpos[y]=p;}
static void bins(int x){int b=c[x]; if(b>MB||in[x])return; bpos[x]=bsz[b]; bkt[b][bsz[b]++]=x;}
static void cfupd(int x){ int want=in[x]&&c[x]>0; if(want&&cfpos[x]<0){cfpos[x]=ncf;cf[ncf++]=x;} else if(!want&&cfpos[x]>=0){int p=cfpos[x];int y=cf[--ncf];cf[p]=y;cfpos[y]=p;cfpos[x]=-1;} }
static void addS(int u){ bdel(u); in[u]=1; Spos[u]=k; S[k++]=u; F+=c[u];
  for(int64_t p=off[u];p<off[u+1];p++){int x=adj[p]; bdel(x); c[x]++; bins(x); if(in[x])cfupd(x);} cfupd(u);}
static void delS(int u){ in[u]=0; int p=Spos[u]; int y=S[--k]; S[p]=y; Spos[y]=p; F-=c[u];
  for(int64_t q=off[u];q<off[u+1];q++){int x=adj[q]; bdel(x); c[x]--; bins(x); if(in[x])cfupd(x);} cfupd(u); bins(u);}
static unsigned *mk; static unsigned mkv;
int main(int argc,char**argv){
  load_graph(atoi(argv[1])); const char*outp=argv[3]; double T=atof(argv[4]); rs^=atol(argv[5])*0x9E3779B97F4A7C15ULL; for(int i=0;i<10;i++)rnd();
  int tt=atoi(argv[6]), tr=atoi(argv[7]); double pn=atof(argv[8]); long RS=getenv("RESTART")?atol(getenv("RESTART")):0; long lastfeas=0; int *bs=malloc(4L*N); int nbs=0;
  in=calloc(N,4);c=calloc(N,4);Spos=calloc(N,4);S=malloc(4L*N);tabu=calloc(N,8);mk=calloc(N,4);
  bpos=malloc(4L*N);for(int i=0;i<=MB;i++)bkt[i]=malloc(4L*N);cfpos=malloc(4L*N);cf=malloc(4L*N);
  for(int x=0;x<N;x++){cfpos[x]=-1;} for(int x=0;x<N;x++) bins(x);
  int *init=calloc(N,4); int k0=read_code(argv[2],init); if(getenv("K0")) k0=atoi(getenv("K0"));
  if(argc>10){ // crossover: keep A&B, each private word of A or B with prob 1/2; then pad to target k with min-c words
    int *i2=calloc(N,4); read_code(argv[9],i2); int tk=atoi(argv[10]); int sh=0;
    for(int x=0;x<N;x++){ if(init[x]&&i2[x]) {addS(x);sh++;} else if((init[x]||i2[x])&&rnd()%2) addS(x); }
    fprintf(stderr,"crossover shared=%d child=%d F=%d\n",sh,k,F);
    while(k<tk){int x=-1; for(int b=0;b<=MB&&x<0;b++) if(bsz[b]) x=bkt[b][rnd()%bsz[b]]; if(x<0)do x=rnd()%N;while(in[x]); addS(x);} 
    while(k>tk){ int u=ncf?cf[rnd()%ncf]:S[rnd()%k]; delS(u);} k0=tk-1; }
  else for(int x=0;x<N;x++) if(init[x]) addS(x);
  if(getenv("KT")){ int kt=atoi(getenv("KT")); while(k>kt){ int bu=-1; for(int i=0;i<ncf;i++){int u=cf[i]; if(bu<0||c[u]>c[bu]) bu=u;} if(bu<0) bu=S[rnd()%k]; delS(bu);} fprintf(stderr,"trimmed to k=%d F=%d\n",k,F); }
  int best=0, bestF=1<<30; double t0=now(); long hist[8]={0};
  int cu[4096],cv[4096];
  while(1){
    if(F==0){ if(k>best){best=k; if(k>k0){char fn[256];sprintf(fn,"%s_%d.txt",outp,k);save_code(fn,in);} fprintf(stderr,"[%.0fs step=%ld] FEASIBLE k=%d\n",now()-t0,step,k);} nbs=k; memcpy(bs,S,4L*k); lastfeas=step;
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
      if(RS && nbs>0 && step-lastfeas>RS){ while(k) delS(S[0]); for(int i=0;i<nbs;i++) addS(bs[i]); 
        int x=-1; for(int b=1;b<=MB&&x<0;b++) if(bsz[b]) x=bkt[b][rnd()%bsz[b]]; addS(x); lastfeas=step; bestF=F; for(int i=0;i<N;i++) tabu[i]=0; fprintf(stderr,"restart at step %ld\n",step); break; }
      delS(bu); addS(bv); tabu[bu]=step+tt+(tr?rnd()%tr:0);
      if(F<bestF) bestF=F; hist[F<7?F:7]++;
    }
    static double lastp=0; if(now()-lastp>60){lastp=now(); fprintf(stderr,"[%.0fs step=%ld] k=%d best=%d F=%d bestF=%d hist1=%ld hist2=%ld hist3+=%ld b=%d,%d,%d\n",now()-t0,step,k,best,F,bestF,hist[1],hist[2],hist[3]+hist[4]+hist[5]+hist[6]+hist[7],bsz[0],bsz[1],bsz[2]);}
  }
  printf("%d\n",best); return 0; }
