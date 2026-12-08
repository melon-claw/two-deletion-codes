// shared: build/cache conflict graph for 2-deletion codes, load via mmap
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
static int n,N; static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd64(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline uint32_t rnd(void){return (uint32_t)(rnd64()>>32);}
static inline double rnd01(void){return (rnd64()>>11)*(1.0/9007199254740992.0);}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+t.tv_nsec*1e-9;}
static int del2(int x,int*out){int k=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){int lo=x&((1<<i)-1),mid=(x>>(i+1))&((1<<(j-i-1))-1),hi=x>>(j+1);int s=lo|(mid<<i)|(hi<<(j-1));int d=0;for(int t=0;t<k;t++)if(out[t]==s){d=1;break;}if(!d)out[k++]=s;}return k;}
static int64_t *off; static int *adj; static int64_t E;
static void build_graph(void){
  int M=1<<(n-2); int buf[200];
  int *cnt=calloc(M+1,4);for(int x=0;x<N;x++){int k=del2(x,buf);for(int t=0;t<k;t++)cnt[buf[t]+1]++;}
  for(int s=0;s<M;s++)cnt[s+1]+=cnt[s];
  int *lst=malloc(4L*cnt[M]),*pos=malloc(4L*M);memcpy(pos,cnt,4L*M);
  for(int x=0;x<N;x++){int k=del2(x,buf);for(int t=0;t<k;t++)lst[pos[buf[t]]++]=x;}
  off=malloc(8L*(N+1));int *mark=calloc(N,4);size_t cap=(size_t)N*1024;E=0;adj=malloc(4*cap);off[0]=0;
  for(int x=0;x<N;x++){int k=del2(x,buf);for(int t=0;t<k;t++)for(int p=cnt[buf[t]];p<cnt[buf[t]+1];p++){int y=lst[p];if(y!=x&&mark[y]!=x+1){mark[y]=x+1;if(E==(int64_t)cap){cap*=2;adj=realloc(adj,4*cap);}adj[E++]=y;}}off[x+1]=E;}
  free(lst);free(cnt);free(pos);free(mark);
}
static void load_graph(int nn){
  n=nn;N=1<<n; char fn[64]; mkdir("/tmp/mh",0755); sprintf(fn,"/tmp/mh/g%d.bin",n);
  int fd=open(fn,O_RDONLY);
  if(fd<0){ build_graph(); char tmp[80]; sprintf(tmp,"%s.%d",fn,getpid()); FILE*f=fopen(tmp,"wb");
    fwrite(&E,8,1,f); fwrite(off,8,N+1,f); fwrite(adj,4,E,f); fclose(f); rename(tmp,fn); return; }
  struct stat st; fstat(fd,&st); char*p=mmap(0,st.st_size,PROT_READ,MAP_SHARED,fd,0);
  E=*(int64_t*)p; off=(int64_t*)(p+8); adj=(int*)(p+8+8L*(N+1));
}
static int read_code(const char*fn,int*in){FILE*f=fopen(fn,"r");if(!f)return -1;char line[80];int s=0;
  while(fgets(line,80,f)){if(line[0]!='0'&&line[0]!='1')continue;int v=0;for(int b=0;b<n;b++)v=v*2+(line[b]-'0');if(!in[v]){in[v]=1;s++;}}fclose(f);return s;}
static void save_code(const char*fn,int*in){char tmp[300];sprintf(tmp,"%s.tmp",fn);FILE*o=fopen(tmp,"w");for(int v=0;v<N;v++)if(in[v]){for(int b=n-1;b>=0;b--)fputc('0'+((v>>b)&1),o);fputc('\n',o);}fclose(o);rename(tmp,fn);}
