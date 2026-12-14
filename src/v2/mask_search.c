/* Sparse paired exponents. Full nonzero assignment intervals permuted by a
 * bijective affine map, one interval per thread. Reject all Tanner four-cycles.
 * Rank-qualified survivors are rechecked on the full binary lifts.
 */
#include <pthread.h>
#include <stdlib.h>
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#define D 16
#define SZ 3000
typedef unsigned long long u64;
int id,p,n,nx,nz,r,nb,nc,cap,ng,ex;
static unsigned char forms[SZ][D];static int mult[SZ],edges[200][2],vars[200][D];
u64 budget,offset,stride,size,seed;
static int gcd(int a,int b){while(b){int c=a%b;a=b;b=c;}return a;}
static inline unsigned val(int *v,int f){
 unsigned a=0;for(int j=0;j<r;j++)a+=v[j]*forms[f][j];return a%p;
}
typedef struct {int penalty,v[D];u64 idx;} Hit;
static void *worker(void *arg){
 long t=(long)arg;int v[D]={0};Hit saved[100];int worst=0,which=0,nh=0;
 u64 connected=0,survive=0,count=0;
 for(u64 i=t;i<budget;i+=4){
  count++;u64 a=((__uint128_t)i*stride+offset)%size;int h=p;
  for(int j=0;j<r;j++){v[j]=a%p;a/=p;if(h!=1)h=gcd(h,v[j]);}
  if(h!=1)continue;
  connected++;int f=0;
  for(;f<nb;f++)if(val(v,f)==0)break;
  if(f<nb)continue;survive++;
  int penalty=0;
  for(;f<nb+nc;f++){
    if(!val(v,f))penalty+=mult[f];
    if(nh==cap&&penalty>=worst)break;
  }
  if(nh==cap&&penalty>=worst)continue;
  int pos=nh<cap?nh++:which;
  saved[pos].penalty=penalty;memcpy(saved[pos].v,v,sizeof(v));saved[pos].idx=i;
  if(nh==cap){worst=-1;for(int z=0;z<cap;z++)if(saved[z].penalty>worst){which=z;worst=saved[z].penalty;}}
 }
 flockfile(stdout);
 for(int h=0;h<nh;h++){
   printf("%d %ld %llu %d",id,t,saved[h].idx,saved[h].penalty);
   for(int j=0;j<r;j++)printf(" %d",saved[h].v[j]);puts("");
 }
 funlockfile(stdout);
 fprintf(stderr,"%d %ld %llu %llu %llu %d\n",id,t,count,connected,survive,nh);
 return 0;
}
int main(){
 while(scanf("%d%d%d%d%d%d%d%llu%llu%llu%llu",&id,&p,&r,&nb,&nc,&cap,&ex,&size,&offset,&stride,&budget)==11){
    if(r>D||nb+nc>SZ||cap>100||p>255||!r||!size||budget>size)abort();
    for(int j=0;j<nb+nc;j++){
        scanf("%d",&mult[j]);for(int k=0;k<r;k++){int u;scanf("%d",&u);forms[j][k]=u;}
    }
    pthread_t workers[4];
    for(long j=0;j<4;j++)if(pthread_create(&workers[j],0,worker,(void *)j))abort();
    for(int j=0;j<4;j++)pthread_join(workers[j],0);
 }
}
