/* Complete a connected basis of r rows to a cubic s by s matrix.
   A spanning row set can be chosen connected by first traversing a
   connected support and adding rows which meet and enlarge the cover.
   Any additional independent rows are adjacent to the cover. */
#include <assert.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
typedef unsigned U;
typedef unsigned long long Count;
static int s,r,distinct,m;
static Count graphs,indep,viable,full;
static U row[22],candidate[1024];
static void emit(void) {
   int h=0;char line[190];int n=2*s;
   memset(line,0,sizeof line);line[0]=n+63;
   for(int i=1;i<n;i++)for(int j=0;j<i;j++){
       if(i>=s&&j<s&&(row[j]>>(i-s)&1))line[h/6+1]|=1u<<(5-h%6);
       h++;
   }
   for(int j=1;j<=(h+5)/6;j++)line[j]+=63;
   puts(line);full++;
}
static void finish(int depth,int i,U once,U twice){
   int need=s-depth;
   if(!need){assert(!once&&!twice);emit();return;}
   if(twice&&need<2)return;
   if(distinct&&m-i<need)return;
   U must=need==2?twice:need==1?once:0;
   for(int k=i;k<m;k++){
       U a=candidate[k];
       if((a&~(once|twice))||(must&~a))continue;
       row[depth]=a;
       finish(depth+1,k+distinct,(once&~a)|(twice&a),twice&~a);
   }
}
int main(int argc,char **argv){
   assert(argc==4);r=atoi(argv[1]);s=atoi(argv[2]);distinct=atoi(argv[3]);
   assert(r<=10&&s<=17&&s>r);
   char line[150];
   while(fgets(line,sizeof(line),stdin)){
       graphs++;
       assert(line[0]==r+s+63);
       U once=0,twice=0,v[1024]={0};
       memset(row,0,sizeof(row));
       for(int j=0;j<s;j++){
           int h=(r+j)*(r+j-1)/2;int d=0;
           for(int i=0;i<r;i++,h++)if((line[1+h/6]-63)>>(5-h%6)&1){row[i]|=1u<<j;d++;}
           assert(d>=1&&d<=3);
           if(d==1)twice|=1u<<j;
           if(d==2)once|=1u<<j;
       }
       int ok=1;
       for(int i=0;i<r&&ok;i++){
           assert(__builtin_popcount(row[i])==3);
           for(int j=0;j<(1<<i);j++){
               v[(1<<i)+j]=row[i]^v[j];
               if(!v[(1<<i)+j]){ok=0;break;}
           }
       }
       if(!ok)continue;
       indep++;m=0;
       int caps[22]={0};
       for(int i=1;i<(1<<r);i++){
           U a=v[i];
           if((distinct&&!(i&(i-1)))||__builtin_popcount(a)!=3||(a&~(once|twice)))continue;
           candidate[m++]=a;
           for(U q=a;q;q&=q-1)caps[__builtin_ctz(q)]++;
       }
       for(int j=0;j<s;j++){
           int z=(once>>j&1)+2*(twice>>j&1);
           if(caps[j]<(distinct?z:!!z))ok=0;
       }
       if(!ok)continue;
       viable++;
       finish(r,0,once,twice);
   }
   fprintf(stderr,"%d %d %d %llu %llu %llu %llu\n",r,s,distinct,graphs,indep,viable,full);
}
