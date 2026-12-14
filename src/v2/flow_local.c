/* Quotient of six edge lengths by multiples of three at each K4 vertex.
 * Input is an orbit of four column profiles. Check all tree phase residues
 * and the three remaining displacements. For odd L pair antipodal endpoints
 * independently, trying all chord complements except the trivial mask. */
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include "transport.h"
typedef unsigned char B;
typedef unsigned W;
enum {N=21,K=42,D=27*N*N*N};
static const int p[6]={0,0,0,1,1,2},q[6]={1,2,3,2,3,3};
static const int H[6][3]={{1,1,0},{-1,0,1},{0,-1,-1},{1,0,0},{0,1,0},{0,0,1}};
static B table[2][D];
static int Q[D];
static int cases[1024][6],nc;
static inline int mod(int a,int L){return (a+4*L)%L;}
static inline int id(int L,int r,int x,int y,int z){
 return ((r*L+mod(x,L))*L+mod(y,L))*L+mod(z,L);
}
static void build(int j,int L){
 B *d=table[j];int n=27*L*L*L;
 memset(d,255,n);d[0]=0;Q[0]=0;
 int m=1;
 for(int i=0;i<m;i++){
  int a=Q[i],b=a;int z=b%L;b/=L;int y=b%L;b/=L;int x=b%L;b/=L;
  for(int e=0;e<6;e++)for(int t=-1;t<=1;t+=2){
   int r=b;
   if(e<3){int u=e==0?9:e==1?3:1,v=r/u%3;r+=u*((v+t+3)%3-v);}
   int w=id(L,r,x+t*H[e][0],y+t*H[e][1],z+t*H[e][2]);
   if(d[w]==255){d[w]=d[a]+1;Q[m++]=w;}
  }
 }
 assert(m==n);for(int i=0;i<n;i++)d[i]+=4;
 if(!(L%6)){
  B old[D];memcpy(old,d,n);
  for(int i=0;i<n;i++){
   int z=i%L,y=i/L%L,x=i/L/L%L,r=i/L/L/L;
   for(int u=1;u<8;u++){
    int j=id(L,r,x+(u&1)*L/2,y+((u>>1)&1)*L/2,z+(u>>2)*L/2);
    if(2*old[j]<d[i])d[i]=2*old[j];
   }
  }
 }
}
static _Thread_local int f[4][4][3],delta[81][6];
static _Thread_local B wt[6][N][K][K],near[3][3][6][K];
static inline int at(int i,int j,int a){return a/3*3+f[i][j][a%3];}
static void make(const int *v){
 for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(j!=i){
  const int *r=moves[v[i]]+3*(j-(j>i));
  f[i][j][0]=0;f[i][j][1]=r[0];f[i][j][2]=r[0]+r[1];
 }
 for(int h=0;h<81;h++){
  int z=h,t[4];for(int j=0;j<4;j++){t[j]=z%3;z/=3;}
  for(int j=0;j<6;j++){
   int a=p[j],b=q[j];delta[h][j]=at(b,a,t[b])-at(a,b,t[a]);
  }
 }
}
static inline W interval(int i,int j,int u,int a){
 int start=at(i,j,(a+1)/2)+u,end=at(i,j,(a+N+1)/2)+u;
 W w=0;for(int z=start;z<end;z++)w|=1U<<(z%N);
 return w;
}
static void arcweights(void){
 for(int e=0;e<6;e++)for(int u=0;u<(e<3?3:N);u++){
  W z[K];
  for(int b=0;b<K;b++)z[b]=interval(q[e],p[e],u,b);
  for(int a=0;a<(e<3?6:K);a++){
   W w=interval(p[e],q[e],0,a);
   for(int b=0;b<K;b++)wt[e][u][a][b]=__builtin_popcount(w^z[b]);
   if(e<3){
    int n=0;for(int j=0;j<=N;j++)for(int b=0;b<K;b++)
      if(wt[e][u][a][b]==j)near[e][u][a][n++]=b;
    assert(n==K);
   }
  }
 }
}
static inline int mn(int i,int j){return i<j?i:j;}
static int half(const int *t,int x,int y,int z,int goal){
 int M=goal-8;
 for(int a=0;a<6;a++){
  const B *b0=near[0][t[0]][a],*b1=near[1][t[1]][a],*b2=near[2][t[2]][a];
  for(int i=0;i<K;i++){
   int b=b0[i],r=wt[0][t[0]][a][b];if(r>=M)break;
   for(int j=0;j<K;j++){
    int c=b1[j],s=r+wt[1][t[1]][a][c];if(s>=M)break;
    int h=wt[3][x][b][c];int u=s+mn(h,N-h);if(u>=M)continue;
    for(int k=0;k<K;k++){
     int d=b2[k],w=u+wt[2][t[2]][a][d];if(w>=M)break;
     int l=wt[4][y][b][d],m=wt[5][z][c][d];
     int cost=w+mn(l,N-l)+mn(m,N-m);
     if(cost>=M)continue;
     if(h+l+m+s+wt[2][t[2]][a][d]==cost)cost+=mn(N-2*h,mn(N-2*l,N-2*m));
     if(cost<M)return 0;
    }
   }
  }
 }
 return 1;
}
static void scan(int *v,int j,int L,int goal){
 int size=27*L*L*L,bytes=(size+7)/8;
 B keep[D/8+1];memset(keep,0,bytes);
 int first=0,passed=0,higher=0;
 const B *d=table[j];
 for(int r=0;r<27;r++){
  int t[3]={r/9,r/3%3,r%3};
  int v0[81][4];
  for(int a=0;a<81;a++){
   int *w=delta[a],e=w[0]+t[0],g=w[1]+t[1],h=w[2]+t[2];
   v0[a][0]=(mod(e,3)*9+mod(g,3)*3+mod(h,3))*L*L*L;
   v0[a][1]=e-g+w[3]+L;v0[a][2]=e-h+w[4]+L;v0[a][3]=g-h+w[5]+L;
  }
  for(int x=0;x<L;x++)for(int y=0;y<L;y++)for(int z=0;z<L;z++){
   int w=255;
   for(int a=0;a<81;a++){
    int *u=v0[a];
    int b=d[u[0]+(((x+u[1])%L)*L+(y+u[2])%L)*L+(z+u[3])%L];
    if(b<w)w=b;
    if(w<goal)break;
   }
   if(w<goal)continue;
   first++;
   if(j && !half(t,x,y,z,goal))continue;
   passed++;int b=id(L,r,x,y,z);keep[b>>3]|=1<<(b&7);
   if(w>goal&&(!j||half(t,x,y,z,goal+1)))higher++;
  }
 }
 if(passed){
  int rec[4]={v[0],L,goal,bytes};
  flockfile(stderr);fwrite(rec,sizeof(int),4,stderr);fwrite(keep,1,bytes,stderr);funlockfile(stderr);
 }
 printf("%d %d %d %d %d %d %d\n",v[0],L,goal,size,first,passed,higher);
}
static void *job(void *arg){
 for(int i=*(int*)arg;i<nc;i+=4){
  int *v=cases[i];make(v+2);scan(v,0,18,17);arcweights();scan(v,1,21,20);
  if(!v[1])scan(v,1,21,18);
 }
 return NULL;
}
int main(){
 while(scanf("%d%d%d%d%d%d",cases[nc],cases[nc]+1,cases[nc]+2,cases[nc]+3,cases[nc]+4,cases[nc]+5)==6){
  assert(++nc<1024);
 }
 assert(nc>0);build(0,18);build(1,21);
 pthread_t threads[4];int ids[4];
 for(int i=0;i<4;i++){ids[i]=i;assert(!pthread_create(threads+i,NULL,job,ids+i));}
 for(int i=0;i<4;i++)pthread_join(threads[i],NULL);
}
