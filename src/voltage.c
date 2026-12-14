// Target projected weight-four logicals in a 10-fibre cyclic lift.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
static int p[10]={1,2,3,4,0,6,7,8,9,5},q[10]={3,5,6,8,9,0,4,2,1,7};
static int A[10][10],R,D[128],T[24][24][24],idx[10][12],ng;
static uint64_t seed=718291507;
static int draw(void){seed^=seed<<13;seed^=seed>>7;seed^=seed<<17;return seed%R;}
static void init(void){
 for(int i=0;i<10;i++){A[i][i]=1;A[p[i]][i]=2+i;A[q[i]][i]=12+i;}
 for(int b=0;b<2;b++){
   for(int u=0;u<1024;u++)if(__builtin_popcount(u)==4){
      int v[4],k=0,ok=1;
      for(int i=0;i<10;i++){
         int n=0;
         for(int j=0;j<10;j++)if(A[i][j] && (u>>j&1))n++;
         if(n%2)ok=0;
         if(u>>i&1)v[k++]=i;
      }
      if(!ok)continue;
      int m=0;
      for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)for(int h=0;h<10;h++)
          if(A[h][v[i]]&&A[h][v[j]]){
            idx[ng][m++]=A[h][v[i]];idx[ng][m++]=A[h][v[j]];
          }
      if(m!=12)abort();
      ng++;
   }
   for(int i=0;i<10;i++)for(int j=0;j<i;j++){
      int t=A[i][j];A[i][j]=A[j][i];A[j][i]=t;
   }
 }
 if(ng!=10)abort();
 for(int i=0;i<128;i++){int a=i%R;D[i]=a<R-a?a:R-a;}
 for(int x=0;x<R;x++)for(int y=0;y<R;y++)for(int z=0;z<R;z++){
   int w=100;
   for(int a=0;a<R;a++)for(int b=0;b<R;b++)for(int c=0;c<R;c++){
      int l=D[a]+D[b]+D[c]+D[R+x+b-a]+D[R+y+c-a]+D[R+z+c-b];if(l<w)w=l;
   }
   T[x][y][z]=w;
 }
}
int main(int argc,char **argv){
 if(argc!=4)return 2;
 R=atoi(argv[1]);long n=atol(argv[2]);int threshold=atoi(argv[3]);
 if(R>23||R<5)return 2;
 init();int a[22]={0},m=0;
 for(long it=0;it<n;it++){
   for(int i=2;i<22;i++)a[i]=draw();
   int t=100;
   for(int i=0;i<ng;i++){
     int *v=idx[i],b=a[v[1]]-a[v[0]],c=a[v[3]]-a[v[2]],d=a[v[5]]-a[v[4]];
     int x=(3*R+a[v[7]]-a[v[6]]+b-c)%R;
     int y=(3*R+a[v[9]]-a[v[8]]+b-d)%R;
     int z=(3*R+a[v[11]]-a[v[10]]+c-d)%R;
     int w=T[x][y][z];if(t>w)t=w;
     if(t<threshold)break;
   }
   if(t>=threshold){
      m++;printf("%d",t);
      for(int i=2;i<22;i++)printf(" %d",a[i]);putchar('\n');
   }
 }
 fprintf(stderr,"r=%d draws=%ld passed=%d\n",R,n,m);
}
