/* Enumerate all voltage classes surviving the quartet bounds, modulo checked
 * symmetries of the projected Tanner graph and reversal of all circles.
 * The generated loops run in coordinates obtained by a unimodular basis change.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#define M 32
#define CUBE (M*M*M)
static int L,s,target,shard,count,limit;
static unsigned char cost[CUBE];
static int score[CUBE],first[CUBE],nfirst;
static inline int ix(int x,int y,int z){return ((x+16*L)%L*L+(y+16*L)%L)*L+(z+16*L)%L;}
static void table(void){
 int m=L*L*L, q[CUBE]={0},end=1;memset(cost,255,m);cost[0]=4;
 int gen[6][3]={{1,0,0},{0,1,0},{0,0,1},{1,1,0},{-1,0,1},{0,-1,-1}};
 for(int t=0;t<end;t++){
  int a=q[t],x=a/L/L,y=a/L%L,z=a%L;
  for(int k=0;k<6;k++)for(int b=-1;b<=1;b+=2){
    int j=ix(x+b*gen[k][0],y+b*gen[k][1],z+b*gen[k][2]);
    if(cost[j]==255){cost[j]=cost[a]+1;q[end++]=j;}
  }
 }
 if(end!=m)abort();
 for(int a=0;a<m;a++){
  int x=a/L/L,y=a/L%L,z=a%L,v[4][4]={{0},{0,0,x,y},{0,-x,0,z},{0,-y,-z,0}},rep=a;
  for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(j!=i)for(int k=0;k<4;k++)if(k!=i&&k!=j){
   int l=6-i-j-k;
   for(int b=-1;b<=1;b+=2){
    int u=ix(b*(v[i][j]+v[j][k]-v[i][k]),b*(v[i][j]+v[j][l]-v[i][l]),b*(v[i][k]+v[k][l]-v[i][l]));
    if(cost[u]!=cost[a])abort();
    if(u<rep)rep=u;
   }
  }
  score[a]=cost[a]*m+rep;if(a==rep&&cost[a]>=target)first[nfirst++]=a;
 }
}
typedef unsigned long long u64;
#include "expand.h"
static void *work(void* arg){
 long id=(long)arg;u64 hits=0,tries=0;
 for(int k=0;k<nfirst;k++){
   int a=first[k];
   if(s==10)loop10(a,shard*4+id,count*4,&hits,&tries);
   else loop7(a,shard*4+id,count*4,&hits,&tries);
 }
 fprintf(stderr,"%d %d %d %d %ld %d %llu %llu\n",s,L,target,shard,id,nfirst,tries,hits);
 return 0;
}
int main(int argc,char **argv){
 if(argc!=7)return 1;
 s=atoi(argv[1]);L=atoi(argv[2]);target=atoi(argv[3]);shard=atoi(argv[4])-1;count=atoi(argv[5]);limit=atoi(argv[6]);
 if(L>M||shard<0||shard>=count)abort();
 table();
 pthread_t t[4];for(long i=0;i<4;i++)if(pthread_create(&t[i],0,work,(void*)i))abort();
 for(int i=0;i<4;i++)pthread_join(t[i],0);
}
