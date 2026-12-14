/* Exact shortest completion of each K4 projection with one occupied site per fibre.
 * Work modulo the spanning tree and BFS the image of the six edge generators. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include <time.h>
#define MAXL 32
static int s,L,step,goal,cap,ng,idx[32][12],A[16][16];
static unsigned char T[MAXL*MAXL*MAXL];
static uint64_t seed,reps;
static int P[10]={1,2,3,4,0,6,7,8,9,5},Q[10]={3,5,6,8,9,0,4,2,1,7};
static void init(){
 for(int i=0;i<s;i++){
    int p=s==7?(i+1)%s:P[i],q=s==7?(i+3)%s:Q[i];
    A[i][i]=1;A[p][i]=i+2;A[q][i]=s+i+2;
 }
 for(int tr=0;tr<2;tr++){
  for(int z=0;z<(1<<s);z++)if(__builtin_popcount((unsigned)z)==4){
   int v[4],cnt=0,ok=1;
   for(int i=0;i<s;i++){
    int r=0;for(int j=0;j<s;j++)if(A[i][j]&&((z>>j)&1))r++;
    if(r&1)ok=0;
    if(z>>i&1)v[cnt++]=i;
   }
   if(!ok)continue;
   int m=0;
   for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)for(int a=0;a<s;a++)
      if(A[a][v[i]] && A[a][v[j]]){idx[ng][m++]=A[a][v[i]];idx[ng][m++]=A[a][v[j]];}
   if(m!=12)abort();ng++;
  }
  for(int i=0;i<s;i++)for(int j=0;j<i;j++){int z=A[i][j];A[i][j]=A[j][i];A[j][i]=z;}
 }
 if(ng!=(s==7?14:10))abort();
 int d[][3]={{1,0,0},{0,1,0},{0,0,1},{1,1,0},{-1,0,1},{0,-1,-1}};
 memset(T,255,sizeof(T));T[0]=0;int q[MAXL*MAXL*MAXL]={0},end=1;
 for(int i=0;i<end;i++){
   int x=q[i],a=x/L/L,b=x/L%L,c=x%L;
   for(int j=0;j<6;j++)for(int h=-1;h<=1;h+=2){
    int y=(((a+L+h*d[j][0])%L)*L+(b+L+h*d[j][1])%L)*L+(c+L+h*d[j][2])%L;
    if(T[y]==255){T[y]=T[x]+1;q[end++]=y;}
   }
 }
 if(end!=L*L*L)abort();
}
static inline uint64_t next(uint64_t *x){
 uint64_t s=*x;s^=s>>12;s^=s<<25;s^=s>>27;*x=s;return s*2685821657736338717ull;
}
static void *run(void *task){
 long id=(long)task;
 uint64_t x=seed+id*0x9e3779b97f4a7c15ull;
 int a[40]={0}; long hist[50]={0},saved[50]={0};
 // spanning tree in the contracted diagonal: P paths then Q[0] if needed
 for(uint64_t r=0;r<reps;r++){
    for(int i=2;i<2*s+2;i++)a[i]=step*((uint64_t)(uint32_t)next(&x)*(L/step)>>32);
    int w=L;
    for(int i=0;i<ng;i++){
     int *v=idx[i],b=a[v[1]]-a[v[0]],c=a[v[3]]-a[v[2]],d=a[v[5]]-a[v[4]];
     int e=(3*L+a[v[7]]-a[v[6]]+b-c)%L;
     int f=(3*L+a[v[9]]-a[v[8]]+b-d)%L;
     int g=(3*L+a[v[11]]-a[v[10]]+c-d)%L;
     int n=T[(e*L+f)*L+g]+4;
     if(n<w)w=n;if(w<goal)break;
    }
    if(w<goal)continue;
    hist[w]++;
    if(saved[w]++>=cap)continue;
    flockfile(stdout);
    printf("{\"s\":%d,\"L\":%d,\"step\":%d,\"bound\":%d,\"seed\":%llu,\"thread\":%ld,\"index\":%llu,\"shifts\":[",s,L,step,w,(unsigned long long)seed,id,(unsigned long long)r);
    for(int i=2;i<2*s+2;i++)printf("%s%d",i>2?",":"",a[i]);puts("]}");funlockfile(stdout);
 }
 flockfile(stderr);
 fprintf(stderr,"s=%d L=%d step=%d target=%d seed=%llu thread=%ld draws=%llu",s,L,step,goal,(unsigned long long)seed,id,(unsigned long long)reps);
 for(int i=0;i<=L;i++)if(hist[i])fprintf(stderr," d%d=%ld",i,hist[i]);fprintf(stderr,"\n");funlockfile(stderr);return 0;
}
int main(int argc,char **argv){
 if(argc!=8)return 1;
 s=atoi(argv[1]);L=atoi(argv[2]);step=atoi(argv[3]);goal=atoi(argv[4]);reps=strtoull(argv[5],0,10);seed=strtoull(argv[6],0,10);cap=atoi(argv[7]);
 if((s!=7&&s!=10)||L<4||L>MAXL||step<1||L%step)return 2;
 init();pthread_t t[4];for(long i=0;i<4;i++)if(pthread_create(t+i,0,run,(void *)i))abort();
 for(int i=0;i<4;i++)pthread_join(t[i],0);return 0;
}
